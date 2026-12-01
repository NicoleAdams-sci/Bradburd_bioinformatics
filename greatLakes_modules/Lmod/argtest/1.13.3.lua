help([[
Name: argtest
Version: 1.13.3
Description: Snakemake pipeline for ARG tests (RILAB), set up for Great Lakes.

Start a new run:
  argtest-init /path/to/my_run
then follow the printed steps (edit config/my_run.yaml, then sbatch).
]])
whatis("Name: argtest")
whatis("Version: 1.13.3")

local base     = "/nfs/turbo/lsa-bradburd/shared/programs/argtest/1.13.3"
local envPath  = pathJoin(base, "env")
local repoPath = pathJoin(base, "argtest_repo")

prepend_path("PATH", pathJoin(envPath, "bin"))
prepend_path("PATH", pathJoin(base, "bin"))   -- argtest-init
setenv("PYTHONNOUSERSITE", "1")
setenv("ARGTEST_HOME", repoPath)
setenv("CONDA_PREFIX", envPath)
