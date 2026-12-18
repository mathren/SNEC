# Project instructions

## Final response summary

After completing a task, invoke the `task-summary` subagent to prepare the user-facing summary. Use its output as the final response.

Give `task-summary` a concise factual account of the work completed, including relevant files changed, checks or tests run and their results, and any remaining issues.


## Runs

When using python: always use `LMXRB` python environment available through `mamba`. Run `init_mamba` first to activate mamba, and then load the LMXRB.

When using fortran: always use the `gfortran` from the `/home/mrenzo/Documents/Research/codes/mesa/mesasdk-dev/` MESA SDK. Activate with `init_MESAdev` before compiling.
