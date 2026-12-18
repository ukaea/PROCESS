"""Plasma geometry models and shape definitions for PROCESS."""

import logging
from enum import IntEnum, unique
from types import DynamicClassAttribute

import jax
import jax.numpy as jnp
from jax import lax

from process.core import constants
from process.core import process_output as po
from process.core.exceptions import ProcessValueError
from process.core.model import Model
from process.data_structure.physics_variables import PlasmaCurrentModel
from process.data_structure.stellarator_variables import StellaratorModel

logger = logging.getLogger(__name__)


@unique
class PlasmaShapeModelType(IntEnum):
    """Enum for plasma shape model types."""

    PROCESS_ORIGINAL = (0, "PROCESS Original Double Arc")
    SAUTER = (1, "Sauter")

    def __new__(cls, value: int, full_name: str):
        """Create a new PlasmaShapeModelType instance."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._full_name_ = full_name
        return obj

    @DynamicClassAttribute
    def full_name(self):
        """The full name of the plasma shape model."""
        return self._full_name_


@unique
class PlasmaGeometryModels(IntEnum):
    """Enum for plasma geometry model types."""

    USER_INPUT = (0, "User Input")
    IPDG89 = (1, "IPDG89")
    STAR_CODE = (2, "STAR Code")
    ZOHM_ITER = (3, "Zohm ITER Scaling")
    MAST_DATA = (4, "Fit to MAST data")
    FIESTA_RUNS = (5, "Fiesta Runs")
    CREATE_DATA_EU_DEMO = (6, "CREATE Data EU DEMO")
    MENARD_2016 = (7, "Menard 2016 ST Scaling")
    UNKNOWN = (8, "Unknown")
    MENARD_1997 = (9, "Menard 1997 ST Scaling")

    def __new__(cls, value: int, description: str):
        """Create a new PlasmaGeometryModels instance."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._description_ = description
        return obj

    @DynamicClassAttribute
    def description(self):
        """The description of the plasma geometry model."""
        return self._description_


@unique
class PlasmaGeometryModelType(IntEnum):
    """Enum for i_plasma_geometry plasma geometry model types."""

    IPDG89_X_POINT = (
        0,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
    )
    STAR_FIESTA = (
        1,
        PlasmaGeometryModels.STAR_CODE,
        PlasmaGeometryModels.STAR_CODE,
        PlasmaGeometryModels.FIESTA_RUNS,
        PlasmaGeometryModels.FIESTA_RUNS,
    )
    ZOHM_ITER_X_POINT = (
        2,
        PlasmaGeometryModels.ZOHM_ITER,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
    )
    ZOHM_ITER_95 = (
        3,
        PlasmaGeometryModels.ZOHM_ITER,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.USER_INPUT,
    )
    IPDG89_95 = (
        4,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
    )
    MAST_DATA_95 = (
        5,
        PlasmaGeometryModels.MAST_DATA,
        PlasmaGeometryModels.MAST_DATA,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
    )
    MAST_DATA_X_POINT = (
        6,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.MAST_DATA,
        PlasmaGeometryModels.MAST_DATA,
    )
    FIESTA_RUNS_95 = (
        7,
        PlasmaGeometryModels.FIESTA_RUNS,
        PlasmaGeometryModels.FIESTA_RUNS,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
    )
    FIESTA_RUNS_X_POINT = (
        8,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.FIESTA_RUNS,
        PlasmaGeometryModels.FIESTA_RUNS,
    )
    INDUCTANCE_SCALING_X_POINT = (
        9,
        PlasmaGeometryModels.UNKNOWN,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
    )
    CREATE_DATA_EU_DEMO_X_POINT = (
        10,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.CREATE_DATA_EU_DEMO,
        PlasmaGeometryModels.IPDG89,
    )
    MENARD_2016_X_POINT = (
        11,
        PlasmaGeometryModels.MENARD_2016,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
    )
    MENARD_1997_X_POINT = (
        12,
        PlasmaGeometryModels.MENARD_1997,
        PlasmaGeometryModels.USER_INPUT,
        PlasmaGeometryModels.IPDG89,
        PlasmaGeometryModels.IPDG89,
    )

    def __new__(
        cls,
        value: int,
        kappa_model: PlasmaGeometryModels,
        triang_model: PlasmaGeometryModels,
        kappa95_model: PlasmaGeometryModels,
        triang95_model: PlasmaGeometryModels,
    ):
        """Create a new PlasmaGeometryModelType instance."""
        obj = int.__new__(cls, value)
        obj._value_ = value
        obj._kappa_model_ = kappa_model
        obj._triang_model_ = triang_model
        obj._kappa95_model_ = kappa95_model
        obj._triang95_model_ = triang95_model
        return obj

    @DynamicClassAttribute
    def kappa_model(self):
        """The kappa model."""
        return self._kappa_model_

    @DynamicClassAttribute
    def triang_model(self):
        """The triangularity model."""
        return self._triang_model_

    @DynamicClassAttribute
    def kappa95_model(self):
        """The kappa95 model."""
        return self._kappa95_model_

    @DynamicClassAttribute
    def triang95_model(self):
        """The triangularity95 model."""
        return self._triang95_model_

    @classmethod
    def _missing_(cls, value):
        try:
            return cls[value]
        except KeyError:
            raise ValueError(
                f"Illegal value for Illegal value for i_plasma_geometry: {value}"
            ) from None


class PlasmaGeom(Model):
    """Class for calculating plasma geometry parameters."""

    def __init__(self):
        self.outfile = constants.NOUT

    def run(self):
        """Plasma geometry parameters

        This method calculates the plasma geometry parameters based on various shaping
        terms and input values. It updates the `physics_variables` with calculated
        values for kappa, triangularity, surface area, volume, etc.

        Raises
        ------
        ProcessValueError
            If the value of `i_plasma_geometry` is illegal.
        """
        xsi = 0.0
        xso = 0.0
        thetai = 0.0
        thetao = 0.0
        xi = 0.0
        xo = 0.0

        # Define plasma minor radius from major radius and aspect ratio
        self.data.physics.rminor = minor_radius(
            rmajor=self.data.physics.rmajor, aspect=self.data.physics.aspect
        )

        # Define the inverse aspect ratio
        self.data.physics.eps = inverse_aspect_ratio(aspect=self.data.physics.aspect)

        # ======================================================================

        match PlasmaGeometryModelType(self.data.physics.i_plasma_geometry):
            case PlasmaGeometryModelType.IPDG89_X_POINT:
                # Use input kappa, self.data.physics.triang values
                #  Rough estimate of 95% values
                #  ITER Physics Design Guidelines: 1989 (Uckan et al. 1990)
                #  (close to previous estimate of (self.data.physics.kappa - 0.04) / 1.1
                #  over a large self.data.physics.kappa range)
                (self.data.physics.kappa95, self.data.physics.triang95) = (
                    x_point_to_95_shape(
                        kappa=self.data.physics.kappa, triang=self.data.physics.triang
                    )
                )

            # ======================================================================

            case PlasmaGeometryModelType.STAR_FIESTA:
                # ST scaling with self.data.physics.aspect ratio [STAR Code]
                # SIM 10/09/2020: Switched to FIESTA ST scaling  from IPDG89
                (
                    self.data.physics.q95_min,
                    self.data.physics.kappa,
                    self.data.physics.triang,
                    self.data.physics.kappa95,
                    self.data.physics.triang95,
                ) = geometry_star_fiesta(eps=self.data.physics.eps)

            # ======================================================================

            case PlasmaGeometryModelType.ZOHM_ITER_X_POINT:
                # Zohm et al. ITER scaling for elongation, input self.data.physics.triang
                # ITER Physics Design Guidelines: 1989 (Uckan et al. 1990)
                (
                    self.data.physics.kappa,
                    self.data.physics.kappa95,
                    self.data.physics.triang95,
                ) = geometry_zohm_iter_x_point(
                    fkzohm=self.data.physics.fkzohm,
                    aspect=self.data.physics.aspect,
                    triang=self.data.physics.triang,
                )

            # ======================================================================

            case PlasmaGeometryModelType.ZOHM_ITER_95:
                # Zohm et al. ITER scaling for elongation,
                # input self.data.physics.triang95
                # ITER Physics Design Guidelines: 1989 (Uckan et al. 1990)
                (
                    self.data.physics.kappa,
                    self.data.physics.triang,
                    self.data.physics.kappa95,
                ) = geometry_zohm_iter_95(
                    fkzohm=self.data.physics.fkzohm,
                    aspect=self.data.physics.aspect,
                    triang95=self.data.physics.triang95,
                )

            # ======================================================================

            case PlasmaGeometryModelType.IPDG89_95:
                # Use input kappa95, self.data.physics.triang95 values
                # ITER Physics Design Guidelines: 1989 (Uckan et al. 1990)
                (self.data.physics.kappa, self.data.physics.triang) = geometry_ipdg89_95(
                    kappa95=self.data.physics.kappa95,
                    triang95=self.data.physics.triang95,
                )

            # ======================================================================

            case PlasmaGeometryModelType.MAST_DATA_95:
                # Use input kappa95, self.data.physics.triang95 values
                # Fit to MAST data (Issue #1086)
                (self.data.physics.kappa, self.data.physics.triang) = (
                    geometry_mast_data_95(
                        kappa95=self.data.physics.kappa95,
                        triang95=self.data.physics.triang95,
                    )
                )

            # ======================================================================

            case PlasmaGeometryModelType.MAST_DATA_X_POINT:
                # Use input kappa, self.data.physics.triang values
                # Fit to MAST data (Issue #1086)
                (self.data.physics.kappa95, self.data.physics.triang95) = (
                    geometry_mast_data_x_point(
                        kappa=self.data.physics.kappa, triang=self.data.physics.triang
                    )
                )

            # ======================================================================

            case PlasmaGeometryModelType.FIESTA_RUNS_95:
                # Use input kappa95, self.data.physics.triang95 values
                # Fit to FIESTA (Issue #1086)
                (self.data.physics.kappa, self.data.physics.triang) = (
                    geometry_fiesta_runs_95(
                        kappa95=self.data.physics.kappa95,
                        triang95=self.data.physics.triang95,
                    )
                )

            # ======================================================================

            case PlasmaGeometryModelType.FIESTA_RUNS_X_POINT:
                # Use input kappa, self.data.physics.triang values
                # Fit to FIESTA (Issue #1086)
                (self.data.physics.kappa95, self.data.physics.triang95) = (
                    geometry_fiesta_runs_x_point(
                        kappa=self.data.physics.kappa, triang=self.data.physics.triang
                    )
                )

            # ======================================================================

            case PlasmaGeometryModelType.INDUCTANCE_SCALING_X_POINT:
                # Use input triang, self.data.physics.ind_plasma_internal_norm values
                # self.data.physics.kappa found from self.data.physics.aspect ratio and
                # plasma internal inductance li(3)
                (
                    self.data.physics.kappa,
                    self.data.physics.kappa95,
                    self.data.physics.triang95,
                ) = geometry_inductance_scaling_x_point(
                    ind_plasma_internal_norm=self.data.physics.ind_plasma_internal_norm,
                    aspect=self.data.physics.aspect,
                    triang=self.data.physics.triang,
                )

            # ======================================================================

            case PlasmaGeometryModelType.CREATE_DATA_EU_DEMO_X_POINT:
                # self.data.physics.kappa95 found from self.data.physics.aspect ratio and
                # stability margin Based on fit to CREATE data. ref Issue #1399
                # valid for EU-DEMO like machine - self.data.physics.aspect
                # ratio 2.6 - 3.6
                # Model updated see Issue #1648
                (
                    self.data.physics.kappa95,
                    self.data.physics.kappa,
                    self.data.physics.triang95,
                ) = geometry_create_eu_demo_x_point(
                    aspect=self.data.physics.aspect,
                    m_s_limit=self.data.physics.m_s_limit,
                    triang=self.data.physics.triang,
                )

            # ======================================================================

            case PlasmaGeometryModelType.MENARD_2016_X_POINT:
                # See Issue #1439
                # self.data.physics.triang is an input
                # self.data.physics.kappa found from self.data.physics.aspect ratio
                # scaling on p32 of Menard: Menard, et al. "Fusion Nuclear Science
                # Facilities and Pilot Plants Based on the Spherical Tokamak."
                # Nucl. Fusion, 2016, 44.
                (
                    self.data.physics.kappa,
                    self.data.physics.kappa95,
                    self.data.physics.triang95,
                ) = geometry_menard_2016_x_point(
                    aspect=self.data.physics.aspect, triang=self.data.physics.triang
                )

            # ======================================================================

            case PlasmaGeometryModelType.MENARD_1997_X_POINT:
                # self.data.physics.triang is an input
                # self.data.physics.kappa found from self.data.physics.aspect ratio
                # scaling from J.E. Menard et al 1997 Nucl. Fusion 37 595 and
                # assume max controllable kappa and assume lᵢ(3) is held constant
                (
                    self.data.physics.kappa,
                    self.data.physics.kappa95,
                    self.data.physics.triang95,
                ) = geometry_menard_1997_x_point(
                    aspect=self.data.physics.aspect, triang=self.data.physics.triang
                )

            case _:
                raise ProcessValueError(
                    "Illegal value for plasma geometry model type",
                    i_plasma_geom=self.data.physics.i_plasma_geom,
                )

        # ======================================================================

        #  Scrape-off layer thicknesses
        if self.data.physics.i_plasma_wall_gap == 0:
            self.data.build.dr_fw_plasma_gap_outboard = scrape_off_layer_thickness(
                rminor=self.data.physics.rminor
            )
            self.data.build.dr_fw_plasma_gap_inboard = scrape_off_layer_thickness(
                rminor=self.data.physics.rminor
            )

        # ======================================================================

        # Find parameters of arcs describing plasma surfaces
        xi, thetai, xo, thetao = arc_angles_and_radii(
            a=self.data.physics.rminor,
            kappa=self.data.physics.kappa,
            triang=self.data.physics.triang,
        )

        #  Surface area - inboard and outboard.  These are not given by Sauter but
        #  the outboard area is required by DCLL and divertor
        xsi, xso = plasma_surface_area(
            rmajor=self.data.physics.rmajor,
            rminor=self.data.physics.rminor,
            xi=xi,
            thetai=thetai,
            xo=xo,
            thetao=thetao,
        )
        self.data.physics.a_plasma_surface_outboard = xso

        # ======================================================================

        # i_plasma_current = 8 specifies use of the Sauter geometry as well as plasma
        # current.
        if (
            PlasmaCurrentModel(self.data.physics.i_plasma_current)
            == PlasmaCurrentModel.SAUTER_SCALING
            or self.data.physics.i_plasma_shape == PlasmaShapeModelType.SAUTER
        ):
            (
                self.data.physics.len_plasma_poloidal,
                self.data.physics.a_plasma_surface,
                self.data.physics.a_plasma_poloidal,
                self.data.physics.vol_plasma,
            ) = sauter_geometry(
                a=self.data.physics.rminor,
                r0=self.data.physics.rmajor,
                kappa=self.data.physics.kappa,
                triang=self.data.physics.triang,
                square=self.data.physics.plasma_square,
            )

        else:
            #  Poloidal perimeter
            self.data.physics.len_plasma_poloidal = plasma_poloidal_perimeter(
                xi=xi, thetai=thetai, xo=xo, thetao=thetao
            )

            #  Volume
            self.data.physics.vol_plasma = scaled_plasma_volume(
                f_vol_plasma=self.data.physics.f_vol_plasma,
                rmajor=self.data.physics.rmajor,
                rminor=self.data.physics.rminor,
                xi=xi,
                thetai=thetai,
                xo=xo,
                thetao=thetao,
            )

            #  Cross-sectional area
            self.data.physics.a_plasma_poloidal = plasma_cross_section(
                xi=xi, thetai=thetai, xo=xo, thetao=thetao
            )

            #  Surface area - sum of inboard and outboard.
            self.data.physics.a_plasma_surface = total_surface_area(xsi=xsi, xso=xso)

        # ======================================================================

    def output(self):
        """Output plasma geometry parameters to file.

        Raises
        ------
        ProcessValueError
            If `n_divertors` has an illegal value.
        """
        po.oheadr(self.outfile, "Plasma Geometry")

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            match self.data.divertor.n_divertors:
                case 0:
                    po.ocmmnt(self.outfile, "Plasma configuration = limiter")
                case 1:
                    po.ocmmnt(
                        self.outfile, "Plasma configuration = single null divertor"
                    )
                case 2:
                    po.ocmmnt(
                        self.outfile, "Plasma configuration = double null divertor"
                    )
                case _:
                    raise ProcessValueError(
                        "Illegal value of n_divertors",
                        n_divertors=self.data.divertor.n_divertors,
                    )
        else:
            po.ocmmnt(self.outfile, "Plasma configuration = stellarator")

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            match self.data.physics.itart:
                case 0:
                    self.data.physics.itart_r = self.data.physics.itart
                    po.ovarre(
                        self.outfile,
                        "Tokamak aspect ratio = Conventional, itart = 0",
                        "(itart)",
                        self.data.physics.itart_r,
                    )
                case 1:
                    self.data.physics.itart_r = self.data.physics.itart
                    po.ovarre(
                        self.outfile,
                        "Tokamak aspect ratio = Spherical, itart = 1",
                        "(itart)",
                        self.data.physics.itart_r,
                    )

        po.ovarre(
            self.outfile,
            "Plasma shaping model",
            "(i_plasma_shape)",
            self.data.physics.i_plasma_shape,
        )

        po.osubhd(
            self.outfile,
            f"{PlasmaShapeModelType(self.data.physics.i_plasma_shape).full_name} "
            "plasma shape model is used :",
        )

        po.ovarre(
            self.outfile, "Major radius (R₀) (m)", "(rmajor)", self.data.physics.rmajor
        )
        po.ovarre(
            self.outfile,
            "Minor radius (a) (m)",
            "(rminor)",
            self.data.physics.rminor,
            "OP ",
        )
        po.ovarre(self.outfile, "Aspect ratio (A)", "(aspect)", self.data.physics.aspect)
        po.ovarre(
            self.outfile,
            "Plasma squareness (ζ)",
            "(plasma_square)",
            self.data.physics.plasma_square,
            "IP",
        )
        po.oblnkl(self.outfile)

        po.ovarre(
            self.outfile,
            "Plasma geometry model",
            "(i_plasma_geometry)",
            self.data.physics.i_plasma_geometry,
        )
        po.oblnkl(self.outfile)
        po.ovarre(
            self.outfile,
            "ITER Physics Basis definition of elongation (κₐ)",
            "(kappa_ipb)",
            self.data.physics.kappa_ipb,
            "OP ",
        )
        po.oblnkl(self.outfile)
        geom_type = PlasmaGeometryModelType(self.data.physics.i_plasma_geometry)

        if self.data.stellarator.istell == StellaratorModel.DISABLED:
            po.ocmmnt(
                self.outfile,
                f"X-Point Elongation set from: {geom_type.kappa_model.description}",
            )

            po.ovarre(
                self.outfile,
                "Elongation, X-point (κₐ)",
                "(kappa)",
                self.data.physics.kappa,
                "IP"
                if geom_type.kappa_model == PlasmaGeometryModels.USER_INPUT
                else "OP",
            )
            if geom_type.kappa_model == PlasmaGeometryModels.ZOHM_ITER:
                po.ovarre(
                    self.outfile,
                    "Zohm scaling adjustment factor",
                    "(fkzohm)",
                    self.data.physics.fkzohm,
                )

            po.oblnkl(self.outfile)

            po.ocmmnt(
                self.outfile,
                f"95% Elongation set from: {geom_type.kappa95_model.description}",
            )
            po.ovarre(
                self.outfile,
                "Elongation, 95% surface (κ₉₅)",
                "(kappa95)",
                self.data.physics.kappa95,
                "IP"
                if geom_type.kappa95_model == PlasmaGeometryModels.USER_INPUT
                else "OP",
            )

            po.oblnkl(self.outfile)

            po.ocmmnt(
                self.outfile,
                f"X-Point Triangularity set from: {geom_type.triang_model.description}",
            )

            po.ovarre(
                self.outfile,
                "Triangularity, X-point (δ)",
                "(triang)",
                self.data.physics.triang,
                "IP "
                if geom_type.triang_model == PlasmaGeometryModels.USER_INPUT
                else "OP",
            )
            po.oblnkl(self.outfile)
            po.ocmmnt(
                self.outfile,
                f"95% Triangularity set from: {geom_type.triang95_model.description}",
            )

            po.ovarre(
                self.outfile,
                "Triangularity, 95% surface (δ₉₅)",
                "(triang95)",
                self.data.physics.triang95,
                "IP "
                if geom_type.triang95_model == PlasmaGeometryModels.USER_INPUT
                else "OP",
            )

            po.oblnkl(self.outfile)

            po.ovarre(
                self.outfile,
                "Plasma poloidal perimeter (m)",
                "(len_plasma_poloidal)",
                self.data.physics.len_plasma_poloidal,
                "OP ",
            )

            po.ovarre(
                self.outfile,
                "Plasma cross-sectional area (m²)",
                "(a_plasma_poloidal)",
                self.data.physics.a_plasma_poloidal,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Plasma surface area (m²)",
                "(a_plasma_surface)",
                self.data.physics.a_plasma_surface,
                "OP ",
            )
            po.ovarre(
                self.outfile,
                "Plasma volume (m³)",
                "(vol_plasma)",
                self.data.physics.vol_plasma,
                "OP ",
            )

        po.oblnkl(self.outfile)


@jax.jit
def minor_radius(rmajor: float, aspect: float) -> float:
    """Plasma minor radius from major radius and aspect ratio.

    Parameters
    ----------
    rmajor : float
        Plasma major radius [m].
    aspect : float
        Aspect ratio.

    Returns
    -------
    float
        Plasma minor radius [m].
    """
    return rmajor / aspect


@jax.jit
def inverse_aspect_ratio(aspect: float) -> float:
    """Inverse aspect ratio.

    Parameters
    ----------
    aspect : float
        Aspect ratio.

    Returns
    -------
    float
        Inverse aspect ratio.
    """
    return 1.0 / aspect


@jax.jit
def scrape_off_layer_thickness(rminor: float) -> float:
    """Scrape-off layer thickness, taken as 10 % of the plasma minor radius.

    Parameters
    ----------
    rminor : float
        Plasma minor radius [m].

    Returns
    -------
    float
        Scrape-off layer thickness [m].
    """
    return 0.1 * rminor


@jax.jit
def x_point_to_95_shape(kappa: float, triang: float) -> tuple[float, float]:
    """95 % surface shaping from X-point values (ITER Physics Design Guidelines 1985).

    ITER 1989 95 % shaping from input X-point elongation and triangularity.

    Parameters
    ----------
    kappa : float
        Plasma separatrix elongation.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa95, triang95)
    """
    return kappa / 1.12, triang / 1.50


@jax.jit
def zohm_iter_kappa(fkzohm: float, aspect: float) -> float:
    """Zohm et al. ITER scaling for the X-point elongation.

    Parameters
    ----------
    fkzohm : float
        Zohm scaling adjustment factor.
    aspect : float
        Aspect ratio.

    Returns
    -------
    float
        Plasma separatrix elongation.
    """
    return fkzohm * jnp.minimum(2.0, 1.5 + 0.5 / (aspect - 1.0))


@jax.jit
def geometry_star_fiesta(eps: float) -> tuple[float, float, float, float, float]:
    """STAR code / FIESTA ST scaling of the plasma shape.

    Parameters
    ----------
    eps : float
        Inverse aspect ratio.

    Returns
    -------
    tuple
        (q95_min, kappa, triang, kappa95, triang95)
    """
    q95_min = 3.0 * (1.0 + 2.6 * eps**2.8)

    kappa = 2.05 * (1.0 + 0.44 * eps**2.1)
    triang = 0.53 * (1.0 + 0.77 * eps**3)

    # Fit to FIESTA (Issue #1086)
    kappa95 = (kappa - 0.39467) / 0.90698
    triang95 = (triang - 0.048306) / 1.3799

    return q95_min, kappa, triang, kappa95, triang95


@jax.jit
def geometry_zohm_iter_x_point(
    fkzohm: float, aspect: float, triang: float
) -> tuple[float, float, float]:
    """Zohm ITER scaling elongation with input X-point triangularity.

    Parameters
    ----------
    fkzohm : float
        Zohm scaling adjustment factor.
    aspect : float
        Aspect ratio.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa, kappa95, triang95)
    """
    kappa = zohm_iter_kappa(fkzohm=fkzohm, aspect=aspect)
    kappa95, triang95 = x_point_to_95_shape(kappa=kappa, triang=triang)
    return kappa, kappa95, triang95


@jax.jit
def geometry_zohm_iter_95(
    fkzohm: float, aspect: float, triang95: float
) -> tuple[float, float, float]:
    """Zohm ITER scaling elongation with input 95 % triangularity.

    Parameters
    ----------
    fkzohm : float
        Zohm scaling adjustment factor.
    aspect : float
        Aspect ratio.
    triang95 : float
        Plasma 95 % surface triangularity.

    Returns
    -------
    tuple
        (kappa, triang, kappa95)
    """
    kappa = zohm_iter_kappa(fkzohm=fkzohm, aspect=aspect)

    # ITER Physics Design Guidelines: 1989 (Uckan et al. 1990)
    triang = 1.5 * triang95

    kappa95 = kappa / 1.12
    return kappa, triang, kappa95


@jax.jit
def geometry_ipdg89_95(kappa95: float, triang95: float) -> tuple[float, float]:
    """ITER 1989 X-point shaping from input 95 % elongation and triangularity.

    Parameters
    ----------
    kappa95 : float
        Plasma 95 % surface elongation.
    triang95 : float
        Plasma 95 % surface triangularity.

    Returns
    -------
    tuple
        (kappa, triang)
    """
    return 1.12 * kappa95, 1.5 * triang95


@jax.jit
def geometry_mast_data_95(kappa95: float, triang95: float) -> tuple[float, float]:
    """MAST data fit from input 95 % elongation and triangularity.

    Parameters
    ----------
    kappa95 : float
        Plasma 95 % surface elongation.
    triang95 : float
        Plasma 95 % surface triangularity.

    Returns
    -------
    tuple
        (kappa, triang)
    """
    kappa = 0.91300 * kappa95 + 0.38654
    triang = 0.77394 * triang95 + 0.18515
    return kappa, triang


@jax.jit
def geometry_mast_data_x_point(kappa: float, triang: float) -> tuple[float, float]:
    """MAST data fit from input X-point elongation and triangularity.

    Parameters
    ----------
    kappa : float
        Plasma separatrix elongation.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa95, triang95)
    """
    kappa95 = (kappa - 0.38654) / 0.91300
    triang95 = (triang - 0.18515) / 0.77394
    return kappa95, triang95


@jax.jit
def geometry_fiesta_runs_95(kappa95: float, triang95: float) -> tuple[float, float]:
    """FIESTA fit from input 95 % elongation and triangularity.

    Parameters
    ----------
    kappa95 : float
        Plasma 95 % surface elongation.
    triang95 : float
        Plasma 95 % surface triangularity.

    Returns
    -------
    tuple
        (kappa, triang)
    """
    kappa = 0.90698 * kappa95 + 0.39467
    triang = 1.3799 * triang95 + 0.048306
    return kappa, triang


@jax.jit
def geometry_fiesta_runs_x_point(kappa: float, triang: float) -> tuple[float, float]:
    """FIESTA fit from input X-point elongation and triangularity.

    Parameters
    ----------
    kappa : float
        Plasma separatrix elongation.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa95, triang95)
    """
    kappa95 = (kappa - 0.39467) / 0.90698
    triang95 = (triang - 0.048306) / 1.3799
    return kappa95, triang95


@jax.jit
def geometry_inductance_scaling_x_point(
    ind_plasma_internal_norm: float, aspect: float, triang: float
) -> tuple[float, float, float]:
    """Elongation from the internal inductance scaling.

    Parameters
    ----------
    ind_plasma_internal_norm : float
        Plasma internal inductance li(3).
    aspect : float
        Aspect ratio.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa, kappa95, triang95)
    """
    kappa = (1.09 + 0.26 / ind_plasma_internal_norm) * (1.5 / aspect) ** 0.4

    kappa95, triang95 = x_point_to_95_shape(kappa=kappa, triang=triang)
    return kappa, kappa95, triang95


@jax.jit
def geometry_create_eu_demo_x_point(
    aspect: float, m_s_limit: float, triang: float
) -> tuple[float, float, float]:
    """CREATE fit for EU-DEMO-like machines (aspect ratio 2.6 - 3.6).

    Fit coefficients a to f are fixed data. Based on fit to CREATE data,
    Issue #1399, model updated in Issue #1648.

    Parameters
    ----------
    aspect : float
        Aspect ratio.
    m_s_limit : float
        Stability margin.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa95, kappa, triang95); kappa95 includes the correction
        applied above 1.77. A negative square root gives NaN and a NumPy
        RuntimeWarning, as in the original calculation.
    """
    a = 3.68436807
    b = -0.27706527
    c = 0.87040251
    d = -18.83740952
    e = -0.27267618
    f = 20.5141261

    kappa95 = (
        -d
        - c * aspect
        - jnp.sqrt(
            (c**2.0 - 4.0 * a * b) * aspect**2.0
            + (2.0 * d * c - 4.0 * a * e) * aspect
            + d**2.0
            - 4.0 * a * f
            + 4.0 * a * m_s_limit
        )
    ) / (2.0 * a)

    kappa95 = lax.cond(
        kappa95 > 1.77,
        lambda k, r: k ** (r) + (0.3 * (k - 1.77) / r),
        lambda k, _r: k,
        kappa95,
        1.77 / kappa95,
    )

    kappa = 1.12 * kappa95
    triang95 = triang / 1.50
    return kappa95, kappa, triang95


@jax.jit
def geometry_menard_2016_x_point(
    aspect: float, triang: float
) -> tuple[float, float, float]:
    """Menard 2016 ST scaling elongation (Issue #1439).

    Parameters
    ----------
    aspect : float
        Aspect ratio.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa, kappa95, triang95)
    """
    kappa = 0.95 * (1.9 + 1.9 / aspect**1.4)
    kappa95, triang95 = x_point_to_95_shape(kappa=kappa, triang=triang)
    return kappa, kappa95, triang95


@jax.jit
def geometry_menard_1997_x_point(
    aspect: float, triang: float
) -> tuple[float, float, float]:
    """Menard 1997 ST scaling elongation.

    Parameters
    ----------
    aspect : float
        Aspect ratio.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        (kappa, kappa95, triang95)
    """
    kappa = 2.93 * (1.8 / aspect) ** 0.4
    kappa95, triang95 = x_point_to_95_shape(kappa=kappa, triang=triang)
    return kappa, kappa95, triang95


@jax.jit
def arc_angles_and_radii(
    a: float, kappa: float, triang: float
) -> tuple[float, float, float, float]:
    """Routine to find parameters used for calculating geometrical
    properties for double-null plasmas.

    This function finds plasma geometrical parameters, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.


    Parameters
    ----------
    a : float
        Plasma minor radius [m].
    kappa : float
        Plasma separatrix elongation.
    triang : float
        Plasma separatrix triangularity.

    Returns
    -------
    :
        A tuple containing:
        - xi (float): Radius of arc describing inboard surface [m]
        - thetai (float): Half-angle of arc describing inboard surface
        - xo (float): Radius of arc describing outboard surface [m]
        - thetao (float): Half-angle of arc describing outboard surface
    """
    t = 1.0 - triang
    denomi = (kappa**2 - t**2) / (2.0 * t)
    thetai = jnp.arctan(kappa / denomi)
    xi = a * (denomi + 1.0 - triang)

    #  Find radius and half-angle of outboard arc

    n = 1.0 + triang
    denomo = (kappa**2 - n**2) / (2.0 * n)
    thetao = jnp.arctan(kappa / denomo)
    xo = a * (denomo + 1.0 + triang)

    return xi, thetai, xo, thetao


@jax.jit
def plasma_surface_area(
    rmajor: float, rminor: float, xi: float, thetai: float, xo: float, thetao: float
) -> tuple[float, float]:
    """Plasma surface area calculation

    This function finds the plasma surface area, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    rmajor : float
        Plasma major radius [m].
    rminor : float
        Plasma minor radius [m].
    xi : float
        Radius of arc describing inboard surface [m].
    thetai : float
        Half-angle of arc describing inboard surface.
    xo : float
        Radius of arc describing outboard surface [m].
    thetao : float
        Half-angle of arc describing outboard surface.

    Returns
    -------
    :
        A tuple containing:
        - xsi (float): Inboard surface area [m^2]
        - xso (float): Outboard surface area [m^2]
    """
    fourpi = 4.0 * jnp.pi

    rc = rmajor - rminor + xi
    xsi = fourpi * xi * (rc * thetai - xi * jnp.sin(thetai))

    rc = rmajor + rminor - xo
    xso = fourpi * xo * (rc * thetao + xo * jnp.sin(thetao))

    return xsi, xso


@jax.jit
def total_surface_area(xsi: float, xso: float) -> float:
    """Total plasma surface area from inboard and outboard areas.

    Parameters
    ----------
    xsi : float
        Inboard surface area [m^2].
    xso : float
        Outboard surface area [m^2].

    Returns
    -------
    float
        Plasma surface area [m^2].
    """
    return xsi + xso


@jax.jit
def plasma_poloidal_perimeter(
    xi: float, thetai: float, xo: float, thetao: float
) -> float:
    """Poloidal perimeter of the plasma.

    Parameters
    ----------
    xi, thetai, xo, thetao : float
        Arc parameters from arc_angles_and_radii

    Returns
    -------
    float
        Poloidal perimeter [m].
    """
    return 2.0 * (xo * thetao + xi * thetai)


@jax.jit
def plasma_volume(
    rmajor: float, rminor: float, xi: float, thetai: float, xo: float, thetao: float
) -> float:
    """Plasma volume calculation
    This function finds the plasma volume, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    rmajor : float
        Plasma major radius [m].
    rminor : float
        Plasma minor radius [m].
    xi : float
        Radius of arc describing inboard surface [m].
    thetai : float
        Half-angle of arc describing inboard surface.
    xo : float
        Radius of arc describing outboard surface [m].
    thetao : float
        Half-angle of arc describing outboard surface.

    Returns
    -------
    :
        Plasma volume [m^3].
    """
    third = 1.0 / 3.0

    rc = rmajor - rminor + xi
    vin = (
        2.0
        * jnp.pi
        * xi
        * (
            rc**2 * jnp.sin(thetai)
            - rc * xi * thetai
            - 0.5 * rc * xi * jnp.sin(2.0 * thetai)
            + xi * xi * jnp.sin(thetai)
            - third * xi * xi * (jnp.sin(thetai)) ** 3
        )
    )

    rc = rmajor + rminor - xo
    vout = (
        2.0
        * jnp.pi
        * xo
        * (
            rc**2 * jnp.sin(thetao)
            + rc * xo * thetao
            + 0.5 * rc * xo * jnp.sin(2.0 * thetao)
            + xo * xo * jnp.sin(thetao)
            - third * xo * xo * (jnp.sin(thetao)) ** 3
        )
    )

    return vout - vin


@jax.jit
def scaled_plasma_volume(
    f_vol_plasma: float,
    rmajor: float,
    rminor: float,
    xi: float,
    thetai: float,
    xo: float,
    thetao: float,
) -> float:
    """Plasma volume scaled by the f_vol_plasma factor.

    Parameters
    ----------
    f_vol_plasma : float
        Plasma volume scaling factor.
    rmajor : float
        Plasma major radius [m].
    rminor : float
        Plasma minor radius [m].
    xi, thetai, xo, thetao : float
        Arc parameters from arc_angles_and_radii

    Returns
    -------
    :
        Plasma volume [m^3].
    """
    return f_vol_plasma * plasma_volume(
        rmajor=rmajor, rminor=rminor, xi=xi, thetai=thetai, xo=xo, thetao=thetao
    )


@jax.jit
def plasma_cross_section(xi: float, thetai: float, xo: float, thetao: float) -> float:
    """Plasma cross-sectional area calculation

    This function finds the plasma cross-sectional area, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    xi : float
        Radius of arc describing inboard surface [m].
    thetai : float
        Half-angle of arc describing inboard surface.
    xo : float
        Radius of arc describing outboard surface [m].
    thetao : float
        Half-angle of arc describing outboard surface.

    Returns
    -------
    :
        Plasma cross-sectional area [m^2].
    """
    return xo**2 * (thetao - jnp.cos(thetao) * jnp.sin(thetao)) + xi**2 * (
        thetai - jnp.cos(thetai) * jnp.sin(thetai)
    )


@jax.jit
def sauter_geometry(
    a: float, r0: float, kappa: float, triang: float, square: float
) -> tuple[float, float, float, float]:
    """Calculate the plasma geometry parameters using the Sauter geometry model.

    Parameters
    ----------
    a : float
        Plasma minor radius [m].
    r0 : float
        Plasma major radius [m].
    kappa : float
        Plasma separatrix elongation.
    triang : float
        Plasma separatrix triangularity.
    square : float
        Plasma squareness.

    Returns
    -------
    :
        A tuple containing:
        - len_plasma_poloidal (float): Poloidal perimeter
        - a_plasma_surface (float): Surface area
        - a_plasma_poloidal (float): Cross-section area
        - vol_plasma (float): Plasma volume


    References
    ----------
        - O. Sauter, “Geometric formulas for system codes including the effect of
          negative triangularity,” Fusion Engineering and Design, vol. 112,
          pp. 633-645, Nov. 2016,
          doi: https://doi.org/10.1016/j.fusengdes.2016.04.033.

    """
    # Calculate w07 parameter from paper from squareness assuming top-down symmetry
    w07 = square + 1

    # Inverse aspect ratio
    eps = a / r0

    # Poloidal perimeter (named Lp in Sauter)
    len_plasma_poloidal = (
        2.0
        * jnp.pi
        * a
        * (1 + 0.55 * (kappa - 1))
        * (1 + 0.08 * triang**2)
        * (1 + 0.2 * (w07 - 1))
    )

    # Surface area (named Ap in Sauter)
    a_plasma_surface = (
        2.0 * jnp.pi * r0 * (1 - 0.32 * triang * eps) * len_plasma_poloidal
    )

    # Cross-section area (named S_phi in Sauter)
    a_plasma_poloidal = jnp.pi * a**2 * kappa * (1 + 0.52 * (w07 - 1))

    # Volume
    vol_plasma = 2.0 * jnp.pi * r0 * (1 - 0.25 * triang * eps) * a_plasma_poloidal

    return (len_plasma_poloidal, a_plasma_surface, a_plasma_poloidal, vol_plasma)


@jax.jit
def iter_physics_basis_elongation(
    vol_plasma: float, rmajor: float, rminor: float
) -> float:
    """Calculate the ITER physics basis elongation.

    This method calculates the ITER physics basis elongation (κₐ) based on the
    aspect ratio and a scaling factor.

    Parameters
    ----------
    vol_plasma :
        Plasma volume [m³].
    rmajor :
        Plasma major radius [m].
    rminor :
        Plasma minor radius [m].

    Returns
    -------
    :
        The calculated ITER physics basis elongation.

    References
    ----------
    - Otto Kardaun, N. K. Thomsen, and Alexander Chudnovskiy,
        “Corrections to a sequence of papers in Nuclear Fusion,” Nuclear Fusion,
        vol. 48, no. 9, pp. 099801099801, Aug. 2008, doi: https://doi.org/10.1088/0029-5515/48/9/099801.
    """
    return (vol_plasma / (2.0 * jnp.pi * rmajor)) / (jnp.pi * rminor**2)


# --------------------------------
# Obsolete legacy calculations
# --------------------------------


@jax.jit
def surfa(a: float, r: float, k: float, d: float) -> tuple[float, float]:
    """Plasma surface area calculation

    This function finds the plasma surface area, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.
    It was the original method in PROCESS.

    Parameters
    ----------
    a : float
        Plasma minor radius [m].
    r : float
        Plasma major radius [m].
    k : float
        Plasma separatrix elongation.
    d : float
        Plasma separatrix triangularity.

    Returns
    -------
    tuple
        A tuple containing:
        - sa (float): Plasma total surface area [m^2]
        - so (float): Plasma outboard surface area [m^2]


    References
    ----------
    - J D Galambos, STAR Code : Spherical Tokamak Analysis and Reactor Code,
    unpublished internal Oak Ridge document
    """
    radco = a * (1.0 + (k**2 + d**2 - 1.0) / (2.0 * (1.0 + d)))
    b = k * a
    thto = jnp.arcsin(b / radco)
    so = 4.0 * jnp.pi * radco * ((r + a - radco) * thto + b)

    #  Inboard side

    radci = a * (1.0 + (k**2 + d**2 - 1.0) / (2.0 * (1.0 - d)))
    thti = jnp.arcsin(b / radci)
    si = 4.0 * jnp.pi * radci * ((r - a + radci) * thti - b)

    sa = so + si

    return sa, so


@jax.jit
def perim(a: float, kap: float, tri: float) -> float:
    """Plasma poloidal perimeter calculation

    This function finds the plasma poloidal perimeter, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    a : float
        Plasma minor radius [m].
    kap : float
        Plasma separatrix elongation.
    tri : float
        Plasma separatrix triangularity.

    Returns
    -------
    float
        Plasma poloidal perimeter [m].


    References
    ----------
    - F/PL/PJK/PROCESS/CODE/047
    """
    #  Inboard arc

    denomi = (tri**2 + kap**2 - 1.0) / (2.0 * (1.0 - tri)) + tri
    thetai = jnp.arctan(kap / denomi)
    xli = a * (denomi + 1.0 - tri)

    #  Outboard arc

    denomo = (tri**2 + kap**2 - 1.0) / (2.0 * (1.0 + tri)) - tri
    thetao = jnp.arctan(kap / denomo)
    xlo = a * (denomo + 1.0 + tri)

    return 2.0 * (xlo * thetao + xli * thetai)


@jax.jit
def fvol(r: float, a: float, kap: float, tri: float) -> float:
    """Plasma volume calculation

    This function finds the plasma volume, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    r : float
        Plasma major radius [m].
    a : float
        Plasma minor radius [m].
    kap : float
        Plasma separatrix elongation.
    tri : float
        Plasma separatrix triangularity.

    Returns
    -------
    float
        Plasma volume [m^3].


    References
    ----------
    - F/MI/PJK/LOGBOOK14, p.41
    - F/PL/PJK/PROCESS/CODE/047
    """
    zn = kap * a

    c1 = ((r + a) ** 2 - (r - tri * a) ** 2 - zn**2) / (2.0 * (1.0 + tri) * a)
    rc1 = r + a - c1
    vout = (
        -0.66666666 * jnp.pi * zn**3
        + 2.0 * jnp.pi * zn * (c1**2 + rc1**2)
        + 2.0
        * jnp.pi
        * c1
        * (zn * jnp.sqrt(rc1**2 - zn**2) + rc1**2 * jnp.arcsin(zn / rc1))
    )

    c2 = (-((r - a) ** 2) + (r - tri * a) ** 2 + zn**2) / (2.0 * (1.0 - tri) * a)
    rc2 = c2 - r + a
    vin = (
        -0.66666 * jnp.pi * zn**3
        + 2.0 * jnp.pi * zn * (rc2**2 + c2**2)
        - 2.0
        * jnp.pi
        * c2
        * (zn * jnp.sqrt(rc2**2 - zn**2) + rc2**2 * jnp.arcsin(zn / rc2))
    )

    return vout - vin


@jax.jit
def xsect0(a: float, kap: float, tri: float) -> float:
    """Plasma cross-sectional area calculation

    This function finds the plasma cross-sectional area, using the
    revolution of two intersecting arcs around the device centreline.
    This calculation is appropriate for plasmas with a separatrix.

    Parameters
    ----------
    a : float
        Plasma minor radius [m].
    kap : float
        Plasma separatrix elongation.
    tri : float
        Plasma separatrix triangularity.

    Returns
    -------
    float
        Plasma cross-sectional area [m^2].

    References
    ----------
    - F/MI/PJK/LOGBOOK14, p.41
    - F/PL/PJK/PROCESS/CODE/047
    """
    denomi = (tri**2 + kap**2 - 1.0) / (2.0 * (1.0 - tri)) + tri
    thetai = jnp.arctan(kap / denomi)
    xli = a * (denomi + 1.0 - tri)

    cti = jnp.cos(thetai)
    sti = jnp.sin(thetai)

    #  Find radius and half-angle of outboard arc

    denomo = (tri**2 + kap**2 - 1.0) / (2.0 * (1.0 + tri)) - tri
    thetao = jnp.arctan(kap / denomo)
    xlo = a * (denomo + 1.0 + tri)

    cto = jnp.cos(thetao)
    sto = jnp.sin(thetao)

    #  Find cross-sectional area

    return xlo**2 * (thetao - cto * sto) + xli**2 * (thetai - cti * sti)
