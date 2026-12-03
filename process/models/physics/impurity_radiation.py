"""Module for impurity radiation calculations and data handling."""

from __future__ import annotations

import dataclasses
import logging
import re
from importlib import resources
from typing import TYPE_CHECKING

import numpy as np
from numba import njit

from process.core.exceptions import ProcessError, ProcessValueError
from process.data_structure.impurity_radiation_variables import (
    N_IMPURITIY_LOSS_FUNCTION_POINTS,
    N_ION_SPECIES,
    IonSpecies,
)
from process.models.physics.profiles import calculate_vol_avg_of_profile

if TYPE_CHECKING:
    from pathlib import Path

    from process.core.data_structure.base import DataStructure
    from process.models.physics.plasma_profiles import PlasmaProfile

logger = logging.getLogger(__name__)


# Names of the physics power variables, in the same order as `imp_label`
SPECIES_POWER_ATTRIBUTES = (
    "p_plasma_rad_hydrogen_mw",
    "p_plasma_rad_helium_mw",
    "p_plasma_rad_beryllium_mw",
    "p_plasma_rad_carbon_mw",
    "p_plasma_rad_nitrogen_mw",
    "p_plasma_rad_oxygen_mw",
    "p_plasma_rad_neon_mw",
    "p_plasma_rad_silicon_mw",
    "p_plasma_rad_argon_mw",
    "p_plasma_rad_iron_mw",
    "p_plasma_rad_nickel_mw",
    "p_plasma_rad_krypton_mw",
    "p_plasma_rad_xenon_mw",
    "p_plasma_rad_tungsten_mw",
)


def initialise_imprad(data: DataStructure):
    """Initialises the impurity radiation data structure

    This routine initialises the impurity radiation data.
    """
    for species in IonSpecies:
        init_imp_element(
            n_species_index=species,
            name_label=species.label,
            len_tab=N_IMPURITIY_LOSS_FUNCTION_POINTS,
            error=0,
            data=data,
        )


@dataclasses.dataclass
class ImpurityDataHeader:
    """Represents a header or metadata section of an impurity data
    file.

    If this is a header for some section of data then the data section
    will be populated with the array of data for which this is a
    header of.
    """

    content: str
    data: list[float] | None = None


def read_impurity_file(impurity_file: Path):
    """Reads an impurity data file and returns a list of ImpurityDataHeader
    objects representing the headers and associated data in the file.

    Parameters
    ----------
    impurity_file : Path
        Path to the impurity data file to read.

    Returns
    -------
    list[ImpurityDataHeader]
        A list of ImpurityDataHeader objects representing the headers and
        associated data in the impurity data file.
    """
    with open(impurity_file) as f:
        data = f.readlines()

    return parse_impurity_file_lines(data)


def parse_impurity_file_lines(lines: list[str]) -> list[ImpurityDataHeader]:
    """Parse the lines of an impurity data file into headers and data sections.

    Parameters
    ----------
    lines : list[str]
        Lines of the impurity data file, as returned by ``readlines()``.

    Returns
    -------
    list[ImpurityDataHeader]
        Headers in file order, each carrying the numeric tokens that follow it.
    """
    file_contents: list[ImpurityDataHeader] = []

    for line in lines:
        # do not parse comments
        clean_line = line.strip().replace("\n", "")
        if clean_line[0:3].upper() in {"C  ", "C ", "C", "C--"}:
            continue

        if re.fullmatch(r"[0-9\.e+\- ]+", clean_line) is not None:
            header = file_contents[-1]

            new_data = clean_line.split(" ")
            if header.data is None:
                header.data = new_data
            else:
                header.data += new_data
        else:
            file_contents.append(ImpurityDataHeader(clean_line))

    return file_contents


def init_imp_element(
    n_species_index: int, name_label: str, len_tab: int, error: int, data: DataStructure
) -> None:
    """Initialise the impurity radiation data for a species.

    This routine initialises the impurity radiation data structure
    for a given impurity species. The Lz versus temperature data are
    read in from file.

    Parameters
    ----------
    n_species_index : int
        Position of species in impurity array
    name_label : str
        Species name
    len_tab : int
        Length of temperature and Lz tables
    error : int
        Error flag; 0 = okay, 1 = missing impurity data
    data : DataStructure
        Data structure containing impurity radiation information

    Raises
    ------
    ProcessValueError
        If illegal impurity number is provided
    FileNotFoundError
        If impurity data files are missing
    ProcessError
        If required data cannot be located in files
    """
    if error == 1:
        return

    if n_species_index not in IonSpecies:
        raise ProcessValueError(
            "Illegal impurity number", number=n_species_index, max=N_ION_SPECIES
        )

    data.impurity_radiation.impurity_arr_len_tab[n_species_index] = len_tab
    if len_tab > N_IMPURITIY_LOSS_FUNCTION_POINTS:
        print(
            f"ERROR: len_tab is {len_tab} but has a maximum value of "
            f"{N_IMPURITIY_LOSS_FUNCTION_POINTS}"
        )

    impurity_dir = resources.files("process") / "data/lz_non_corona_14_elements/"

    lz_file = impurity_dir / f"{name_label}_lz_tau.dat"
    z_file = impurity_dir / f"{name_label}_z_tau.dat"

    if not lz_file.exists() or not z_file.exists():
        raise FileNotFoundError(
            f"Cannot find one or both of the impurity datafiles: {lz_file}, {z_file}"
        )

    lz_data = read_impurity_file(lz_file)
    z_data = read_impurity_file(z_file)

    Te = None
    lz = None

    for header in lz_data:
        if "Te[eV]" in header.content:
            Te = np.asarray(header.data, dtype=float)

        if "infinite confinement" in header.content:
            lz = np.asarray(header.data, dtype=float)

    if Te is None:
        raise ProcessError(f"Cannot locate Te data in {lz_file}")
    if lz is None:
        raise ProcessError(
            f"Cannot locate Lz for infinite confinement data in {lz_file}"
        )

    zav = None
    for header in z_data:
        if "infinite confinement" in header.content:
            zav = np.asarray(header.data, dtype=float)

    if zav is None:
        raise ProcessError(
            f"Cannot locate Zav for infinite confinement data in {z_file}"
        )

    data.impurity_radiation.temp_impurity_keV_array[n_species_index, :] = Te * 1e-3
    data.impurity_radiation.pden_impurity_lz_nd_temp_array[n_species_index, :] = lz
    data.impurity_radiation.impurity_arr_zav[n_species_index, :] = zav


def create_f_rad_core_profile(
    rho: np.array, radius_plasma_core_norm: float, f_p_plasma_core_rad_reduction: float
) -> np.array:
    """
    Creates an array of the same length as `rho` filled with the value of
    `f_p_plasma_core_rad_reduction` for values of `rho` less than
    `radius_plasma_core_norm` and 0 for values of `rho` greater than or equal to
    `radius_plasma_core_norm`.

    Parameters
    ----------
    rho: np.array
        normalised minor radius
    radius_plasma_core_norm: float
        normalised radius defining the 'core' region
    f_p_plasma_core_rad_reduction: float
        fraction of radiation from the core region

    Returns
    -------
        f_rad_core_profile - array filled with the f_p_plasma_core_rad_reduction
    """
    f_rad_core_profile = np.zeros(len(rho))
    rho_mask = rho < radius_plasma_core_norm
    f_rad_core_profile[rho_mask] = f_p_plasma_core_rad_reduction

    return f_rad_core_profile


def calculate_average_charge_at_temp(
    imp_element_index: int, temp_electron_kev: np.array | float, data: DataStructure
) -> np.array | float:
    """Calculates electron temperature dependent average atomic charge (Z) for a given
    impurity element.

    Parameters
    ----------
    imp_element_index:
        Impurity element index
    temp_electron_kev:
        electron temperature [keV]
    data:
        DataStructure containing impurity radiation data

    Returns
    -------
    numpy.array
        zav_of_te - electron temperature dependent average atomic charge [-]
    """
    return _calculate_average_charge_at_temp_compiled(
        imp_element_index=imp_element_index,
        temp_electron_kev=temp_electron_kev,
        temp_impurity_keV_array=data.impurity_radiation.temp_impurity_keV_array,
        impurity_arr_zav=data.impurity_radiation.impurity_arr_zav,
        impurity_arr_len_tab=data.impurity_radiation.impurity_arr_len_tab,
    )


@njit(cache=True)
def _calculate_average_charge_at_temp_compiled(
    imp_element_index: int,
    temp_electron_kev: np.array,
    temp_impurity_keV_array: np.array,
    impurity_arr_zav: np.array,
    impurity_arr_len_tab: np.array,
) -> np.array:
    """Calculates electron temperature dependent average atomic charge (Z) for a given
    impurity element.

    Parameters
    ----------
    imp_element_index:
        Impurity element index [-]
    temp_electron_kev:
        electron temperature [keV]
    temp_impurity_keV_array:
        2D array of impurity temperatures [keV] for each impurity element
    impurity_arr_zav:
        2D array of average charge values for each impurity element at the corresponding
        temperatures in temp_impurity_keV_array [-]
    impurity_arr_len_tab:
        1D array of the length of the temperature and average charge tables for each
        impurity element [-]

    Returns
    -------
    n_charge_impurity_average:
        electron temperature dependent average atomic charge of impurity element at the
        given temperature(s) [-]

    """
    bins = temp_impurity_keV_array[imp_element_index]
    indices = np.digitize(temp_electron_kev, bins)
    indices[indices >= bins.shape[0]] = bins.shape[0] - 1
    indices[indices < 0] = 0
    # Use numpy.interp for linear interpolation in log space
    n_charge_impurity_average = np.interp(
        np.log(temp_electron_kev),
        np.log(temp_impurity_keV_array[imp_element_index, :]),
        impurity_arr_zav[imp_element_index, :],
    )

    # less_than_imp_temp_mask = temp_electron_profile_kev values less than impurity
    # temperature
    less_than_imp_temp_mask = (
        temp_electron_kev <= temp_impurity_keV_array[imp_element_index, 0]
    )

    # Sets n_charge_impurity_average to the value at the lowest temperature in the table
    # for temperatures below the lowest temperature in the table.
    n_charge_impurity_average[less_than_imp_temp_mask] = impurity_arr_zav[
        imp_element_index, 0
    ]

    # greater_than_imp_temp_mask = temp_electron_profile_kev values higher than impurity
    # temperature.
    greater_than_imp_temp_mask = (
        temp_electron_kev
        >= temp_impurity_keV_array[
            imp_element_index, (impurity_arr_len_tab[imp_element_index]) - 1
        ]
    )

    # Sets n_charge_impurity_average to the value at the highest temperature in the
    # table for temperatures above the highest temperature in the table.
    n_charge_impurity_average[greater_than_imp_temp_mask] = impurity_arr_zav[
        imp_element_index, impurity_arr_len_tab[imp_element_index] - 1
    ]

    return n_charge_impurity_average


def calculate_impurity_radiation_power_density(
    imp_element_index: int,
    nd_electron_profile: np.array,
    temp_electron_profile_kev: np.array,
    data: DataStructure,
) -> np.array:
    """
    Calculates the impurity radiation density [W/m³] based on the electron density and
    temperature profiles.

    Parameters
    ----------
    imp_element_index:
        Impurity element index
    nd_electron_profile:
        electron density profile [m⁻³]
    temp_electron_profile_kev:
        electron temperature profile [keV]

    Returns
    -------
    pden_impurity_profile - total impurity radiation density [W/m³]

    Notes
    -----
    -Temperatures outside the range of the L(Z,Tₑ) table are handled by using the
    L(Z,Tₑ) value at the closest temperature in the table,
    """
    return calculate_impurity_radiation_power_density_kernel(
        f_nd_impurity=data.impurity_radiation.f_nd_impurity_electrons[imp_element_index],
        table_length=data.impurity_radiation.impurity_arr_len_tab[imp_element_index],
        temp_impurity_keV_row=data.impurity_radiation.temp_impurity_keV_array[
            imp_element_index, :
        ],
        pden_impurity_lz_nd_temp_row=data.impurity_radiation.pden_impurity_lz_nd_temp_array[
            imp_element_index, :
        ],
        nd_electron_profile=nd_electron_profile,
        temp_electron_profile_kev=temp_electron_profile_kev,
    )


def calculate_impurity_radiation_power_density_kernel(
    f_nd_impurity: float,
    table_length: int,
    temp_impurity_keV_row: np.ndarray,
    pden_impurity_lz_nd_temp_row: np.ndarray,
    nd_electron_profile: np.ndarray,
    temp_electron_profile_kev: np.ndarray,
) -> np.ndarray:
    """Calculate the impurity radiation density [W/m³] from explicit table operands.

    Parameters
    ----------
    f_nd_impurity : float
        Impurity electron density fraction fᵢ [-]
    table_length : int
        Number of valid entries in the temperature table
    temp_impurity_keV_row : np.ndarray
        Temperature table for the element [keV], full row
    pden_impurity_lz_nd_temp_row : np.ndarray
        L(Z, Tₑ) loss function table for the element [W m³], full row
    nd_electron_profile : np.ndarray
        Electron density profile [m⁻³]
    temp_electron_profile_kev : np.ndarray
        Electron temperature profile [keV]

    Returns
    -------
    np.ndarray
        Total impurity radiation density [W/m³]
    """
    bins = temp_impurity_keV_row[:table_length]
    indices = np.digitize(temp_electron_profile_kev, bins)
    indices[indices >= bins.shape[0]] = bins.shape[0] - 1
    indices[indices < 0] = 0

    # Use numpy.interp for linear interpolation in log-log space to find the
    # loss function values for the given temperature profile L(Z, Tₑ).
    # If the temperature profile is out of the bounds of the data use the last know
    # value
    power_loss_function = np.exp(
        np.interp(
            x=np.log(temp_electron_profile_kev),
            xp=np.log(temp_impurity_keV_row),
            fp=np.log(pden_impurity_lz_nd_temp_row),
            left=np.log(pden_impurity_lz_nd_temp_row[0]),
            right=np.log(pden_impurity_lz_nd_temp_row[-1]),
        )
    )

    # W/m³ = nᵢ * nₑ * L(Z, Tₑ)
    # nᵢ = fᵢ * nₑ
    return (
        f_nd_impurity * nd_electron_profile * nd_electron_profile * power_loss_function
    )


def select_active_impurity_indices(f_nd_impurity_electrons: np.ndarray) -> np.ndarray:
    """Return the indices of impurity species with a non-negligible electron fraction.

    Parameters
    ----------
    f_nd_impurity_electrons : np.ndarray
        Impurity electron density fractions fᵢ [-]

    Returns
    -------
    np.ndarray
        Indices of species whose fraction is greater than 1e-30.
    """
    return np.nonzero(f_nd_impurity_electrons > 1.0e-30)[0]


def calculate_core_edge_radiation_profiles(
    pden_impurity_radiation_profile: np.ndarray,
    rho: np.ndarray,
    radius_plasma_core_norm: float,
    f_p_plasma_core_rad_reduction: float,
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Split the total impurity radiation profile into reduced core, core and edge.

    Parameters
    ----------
    pden_impurity_radiation_profile : np.ndarray
        Total impurity radiation power density profile [MW/m³]
    rho : np.ndarray
        Normalised minor radius grid [-]
    radius_plasma_core_norm : float
        Normalised radius defining the core region [-]
    f_p_plasma_core_rad_reduction : float
        Core radiation reduction factor [-]

    Returns
    -------
    tuple[np.ndarray, np.ndarray, np.ndarray]
        Reduced core profile, full core profile and edge profile [MW/m³]
    """
    pden_impurity_core_rad_reduced_profile = pden_impurity_radiation_profile * (
        create_f_rad_core_profile(
            rho=rho,
            radius_plasma_core_norm=radius_plasma_core_norm,
            f_p_plasma_core_rad_reduction=f_p_plasma_core_rad_reduction,
        )
    )

    # Full core radiation profile without any reduction factor.
    pden_impurity_core_rad_profile = pden_impurity_radiation_profile * (
        create_f_rad_core_profile(
            rho=rho,
            radius_plasma_core_norm=radius_plasma_core_norm,
            f_p_plasma_core_rad_reduction=1.0,
        )
    )

    # Edge radiation profile from the full profile and the edge region.
    fradedge_profile = np.zeros_like(rho)
    fradedge_profile[rho >= radius_plasma_core_norm] = 1.0
    pden_impurity_rad_edge_profile = pden_impurity_radiation_profile * fradedge_profile

    return (
        pden_impurity_core_rad_reduced_profile,
        pden_impurity_core_rad_profile,
        pden_impurity_rad_edge_profile,
    )


def calculate_vol_avg_radiation_mw(
    profile_x: np.ndarray, profile_y: np.ndarray, profile_dx: float | None
) -> float:
    """Volume-average a radiation power density profile and convert to MW/m³.

    Parameters
    ----------
    profile_x : np.ndarray
        Normalised radius grid [-]
    profile_y : np.ndarray
        Radiation power density profile [W/m³]
    profile_dx : float | None
        Grid spacing passed to ``calculate_vol_avg_of_profile``

    Returns
    -------
    float
        Volume-averaged radiation power density [MW/m³]
    """
    # 1e-6 converts from W/m³ to MW/m³
    return 1.0e-6 * calculate_vol_avg_of_profile(
        profile_x=profile_x, profile_y=profile_y, profile_dx=profile_dx
    )


def is_core_edge_total_consistent(
    pden_core_vol_avg_mw: float,
    pden_edge_vol_avg_mw: float,
    pden_total_vol_avg_mw: float,
) -> bool:
    """Check that the core and edge volume averages sum to the total.

    Parameters
    ----------
    pden_core_vol_avg_mw : float
        Volume-averaged core radiation power density [MW/m³]
    pden_edge_vol_avg_mw : float
        Volume-averaged edge radiation power density [MW/m³]
    pden_total_vol_avg_mw : float
        Volume-averaged total radiation power density [MW/m³]

    Returns
    -------
    bool
        True if edge + core is close to the total (rtol=1e-9, atol=1e-12).
    """
    return bool(
        np.isclose(
            pden_edge_vol_avg_mw + pden_core_vol_avg_mw,
            pden_total_vol_avg_mw,
            rtol=1.0e-9,
            atol=1.0e-12,
        )
    )


class ImpurityRadiation:
    """Calculates the impurity radiation losses for given temperature and
    density profiles. The considers the  total impurity radiation from the core
    (pden_impurity_core_rad_reduced_vol_avg_mw) and total impurity radiation
    (pden_impurity_rad_total_vol_avg_mw) [MW/(m³)]. The class is used to sum the impurity
    radiation loss from each impurity element to find the total impurity radiation loss.
    """

    def __init__(self, plasma_profile: PlasmaProfile, data_structure: DataStructure):
        """Initialize the ImpurityRadiation class.

        Parameters
        ----------
        plasma_profile :
            Parameterises the density and temperature profiles.
        """
        self.data = data_structure
        self.plasma_profile = plasma_profile
        self.reset()

    def reset(self) -> None:
        """Reset the impurity element selection and all accumulated profiles
        and volume averages so the instance can be reused between evaluations.
        """
        self.imp = select_active_impurity_indices(
            self.data.impurity_radiation.f_nd_impurity_electrons
        )

        self.pden_impurity_radiation_profile = np.zeros(
            self.data.physics.n_plasma_profile_elements
        )
        "Profile of the total impurity radiation power density [MW/m³]"
        self.pden_impurity_core_rad_profile = np.zeros(
            self.data.physics.n_plasma_profile_elements
        )
        "Profile of the impurity radiation power density from the core [MW/m³]"
        self.pden_impurity_core_rad_reduced_profile = np.zeros(
            self.data.physics.n_plasma_profile_elements
        )
        "Profile of the reduced core impurity radiation power density [MW/m³]"
        self.pden_impurity_rad_edge_profile = np.zeros(
            self.data.physics.n_plasma_profile_elements
        )
        "Profile of the impurity radiation power density from the edge [MW/m³]"

        self.pden_impurity_rad_total_vol_avg_mw = 0.0
        "Volume-averaged total impurity radiation power density [MW/m³]"
        self.pden_impurity_core_rad_reduced_vol_avg_mw = 0.0
        "Volume-averaged reduced core impurity radiation power density [MW/m³]"
        self.pden_impurity_core_rad_vol_avg_mw = 0.0
        "Volume-averaged core impurity radiation power density [MW/m³]"
        self.pden_impurity_rad_edge_vol_avg_mw = 0.0
        "Volume-averaged edge impurity radiation power density [MW/m³]"

    def run(self):
        """ImpurityRadiation model isn't run"""

    def output(self):
        """ImpurityRadiation model has no output"""

    def calculate_species_radiation_powers(self) -> dict[str, tuple[float, float]]:
        """Calculate the volume-averaged radiation power density and the total
        radiation power of every ion species, including those with zero density.
        Only intended to be run at output.

        Returns
        -------
        dict[str, tuple[float, float]]
            Volume-averaged radiation power density [MW/m³] and total radiation
            power [MW] (density multiplied by the plasma volume), keyed by the
            species label.
        """
        species_powers = {}
        p_plasma_rad_impurities_mw = 0.0

        for species in IonSpecies:
            pden_vol_avg_mw = 0.0
            if (
                self.data.impurity_radiation.f_nd_impurity_electrons[species.index]
                > 1e-30
            ):
                pden_profile = calculate_impurity_radiation_power_density(
                    imp_element_index=species.index,
                    nd_electron_profile=self.plasma_profile.neprofile.profile_y,
                    temp_electron_profile_kev=self.plasma_profile.teprofile.profile_y,
                    data=self.data,
                )
                # 1e-6 converts from W/m³ to MW/m³
                pden_vol_avg_mw = calculate_vol_avg_radiation_mw(
                    profile_x=self.plasma_profile.neprofile.profile_x,
                    profile_y=pden_profile,
                    profile_dx=self.plasma_profile.neprofile.profile_dx,
                )

            p_mw = pden_vol_avg_mw * self.data.physics.vol_plasma
            species_powers[species.symbol] = (pden_vol_avg_mw, p_mw)
            setattr(self.data.physics, f"p_plasma_rad_{species.full_name}_mw", p_mw)

            if species.is_impurity:
                p_plasma_rad_impurities_mw += p_mw

                self.data.physics.p_plasma_rad_impurities_mw = p_plasma_rad_impurities_mw
        return species_powers

    def map_imprad_profile(self):
        """Map imprad_profile() over each impurity element index."""
        list(map(self.imprad_profile, self.imp))

    def imprad_profile(self, imp_element_index: int) -> None:
        """Calculates the impurity radiation losses for given temperature
        and density profiles.

        Parameters
        ----------
        imp_element_index:
            Index used to access different impurity radiation elements

        """
        pden_impurity_radiation_profile = calculate_impurity_radiation_power_density(
            imp_element_index=imp_element_index,
            nd_electron_profile=self.plasma_profile.neprofile.profile_y,
            temp_electron_profile_kev=self.plasma_profile.teprofile.profile_y,
            data=self.data,
        )

        self.pden_impurity_radiation_profile = np.add(
            self.pden_impurity_radiation_profile, pden_impurity_radiation_profile
        )

    def calculate_radiation_core_edge_profiles(self) -> None:
        """Calculate the impurity radiation specified core and edge profiles"""
        (
            self.pden_impurity_core_rad_reduced_profile,
            self.pden_impurity_core_rad_profile,
            self.pden_impurity_rad_edge_profile,
        ) = calculate_core_edge_radiation_profiles(
            pden_impurity_radiation_profile=self.pden_impurity_radiation_profile,
            rho=self.plasma_profile.neprofile.profile_x,
            radius_plasma_core_norm=self.data.impurity_radiation.radius_plasma_core_norm,
            f_p_plasma_core_rad_reduction=self.data.impurity_radiation.f_p_plasma_core_rad_reduction,
        )

    def calculate_vol_avg_radiation_loss_profiles(self) -> None:
        """Calculate the plasma volume averaged power density for the impurity
        profiles

        Raises
        ------
        ProcessValueError
            If the sum of core and edge impurity radiation does not match the total
            volume averaged radiation.

        """
        self.pden_impurity_rad_total_vol_avg_mw = calculate_vol_avg_radiation_mw(
            profile_x=self.plasma_profile.neprofile.profile_x,
            profile_y=self.pden_impurity_radiation_profile,
            profile_dx=self.plasma_profile.neprofile.profile_dx,
        )

        # This volume average is still over the full plasma volume even though its
        # just for the core
        self.pden_impurity_core_rad_reduced_vol_avg_mw = calculate_vol_avg_radiation_mw(
            profile_x=self.plasma_profile.neprofile.profile_x,
            profile_y=self.pden_impurity_core_rad_reduced_profile,
            profile_dx=self.plasma_profile.neprofile.profile_dx,
        )

        # This volume average is still over the full plasma volume even though its
        # just for the core
        self.pden_impurity_core_rad_vol_avg_mw = calculate_vol_avg_radiation_mw(
            profile_x=self.plasma_profile.neprofile.profile_x,
            profile_y=self.pden_impurity_core_rad_profile,
            profile_dx=self.plasma_profile.neprofile.profile_dx,
        )

        # This volume average is still over the full plasma volume even though its
        # just for the edge
        self.pden_impurity_rad_edge_vol_avg_mw = calculate_vol_avg_radiation_mw(
            profile_x=self.plasma_profile.neprofile.profile_x,
            profile_y=self.pden_impurity_rad_edge_profile,
            profile_dx=self.plasma_profile.neprofile.profile_dx,
        )

        if not is_core_edge_total_consistent(
            pden_core_vol_avg_mw=self.pden_impurity_core_rad_vol_avg_mw,
            pden_edge_vol_avg_mw=self.pden_impurity_rad_edge_vol_avg_mw,
            pden_total_vol_avg_mw=self.pden_impurity_rad_total_vol_avg_mw,
        ):
            raise ProcessValueError(
                "The sum of core and edge impurity radiation does not match the total "
                "volume averaged radiation."
            )

    def calculate_imprad(self) -> None:
        """Call the map function to calculate impurity radiation parameters for each
        impurity element. Calculate the radiation loss profiles, and integrate them to
        find the total values for radiation loss.
        """
        self.reset()
        self.map_imprad_profile()
        self.calculate_radiation_core_edge_profiles()
        self.calculate_vol_avg_radiation_loss_profiles()
