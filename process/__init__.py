"""PROCESS systems code"""

import logging
from importlib.metadata import version

import jax
from platformdirs import user_cache_path

# setup the package "root" logger, every other logger in PROCESS
# will inherit from this (implicitly, based on the namespace)
root_logger = logging.getLogger(__name__)
root_logger.setLevel(logging.DEBUG)

__version__ = version("process")

# TODO: better/safer place for this?
jax.config.update("jax_enable_x64", True)
jax.config.update(
    "jax_compilation_cache_dir",
    user_cache_path(appname="PROCESS-jax", appauthor="ukaea").as_posix(),
)
jax.config.update("jax_persistent_cache_min_entry_size_bytes", -1)
jax.config.update("jax_persistent_cache_min_compile_time_secs", 0)
jax.config.update("jax_persistent_cache_enable_xla_caches", "all")
