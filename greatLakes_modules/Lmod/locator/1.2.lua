-- -*- lua -*-
help([[
Name: locator
Version: 1.2
Description: Machine learning method for predicting the geographic origin of a sample from genotype or sequencing data
Note: Ignore TensorFlow warnings of missing GPU/CUDA libraries. Will run on CPUs.
]])

whatis("Name: Locator")
whatis("Version: 1.2")
whatis("Description: Machine learning method for predicting the geographic origin of a sample from genetic data")
whatis("Note: Ignore TensorFlow warnings of missing GPU/CUDA libraries. Will run on CPUs")

-- Load necessary modules

-- Define the base installation directory
local envPath = "/nfs/turbo/lsa-bradburd/shared/programs/locator_env"

-- Set environment paths
prepend_path("PATH", pathJoin(envPath, "bin"))
prepend_path("MANPATH", pathJoin(envPath, "share/man"))

-- Ignore user's ~/.local packages so they don't override env
setenv("PYTHONNOUSERSITE", "1")

-- Hide TensorFlow's INFO/WARNING messages (e.g. missing CUDA libraries); errors still show
-- To see full log use `export TF_CPP_MIN_LOG_LEVEL=0`
setenv("TF_CPP_MIN_LOG_LEVEL", "2")

-- Set environment variables
setenv("CONDA_PREFIX", envPath)
setenv("CONDA_DEFAULT_ENV", "locator")
