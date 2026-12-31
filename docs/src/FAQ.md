# [FAQs](@id FAQ)

## [Why do I encounter installation problems?](@id install_fail)

SBMLExporter.jl is regularly tested on, and should be installable on Linux, macOS and
Windows. If you encounter installation issues on these systems, we recommend checking the
following two common causes:

1. an incorrectly installed or outdated Julia version,
2. outdated package dependencies.

First, ensure that a supported Julia version is used. SBMLExporter is tested with Julia LTS
version **1.10** and the latest stable version. Using an earlier version may result in
installation failures. To reliably install and manage Julia versions across operating
systems, we strongly recommend using [juliaup](https://github.com/JuliaLang/juliaup). If you
are constrained to using an older Julia version, for example on an HPC cluster, and
encounter problems, please file an issue on
[GitHub](https://github.com/sebapersson/SBMLExporter.jl/issues).

Second, installation failures may result from outdated versions of SBMLExporter
dependencies. For example, if SBMLExporter is installed into the global Julia environment,
older versions of other packages may prevent the latest version from being installed. To
avoid this, it is recommended to install SBMLExporter in a new, isolated environment. For
example, to install it in an environment named `sbmlexporter_project`, run the following in
the Julia REPL:

```julia
using Pkg
Pkg.activate("sbmlexporter_project")
Pkg.add("SBMLExporter")
# Add any additional packages as needed
```

If you need to install SBMLExporter into an existing environment and encounter issues,
updating all packages may resolve the problem:

```julia
Pkg.update()
```

This is because SBMLExporter depends on numerous packages from the actively developing Julia
[SciML ecosystem](https://sciml.ai/), such as Catalyst.jl. New releases of these
dependencies sometimes introduce breaking changes, and SBMLExporter is therefore not
compatible with all versions of these packages, which can cause issues if an incompatible
version is already installed in the environment.

Lastly, if you have tried everything above and still experience installation issues, it is
likely a bug in SBMLExporter. In this case, please open an issue on
[GitHub](https://github.com/sebapersson/SBMLExporter.jl).

## Why do I get a warning about `tstops` when exporting a model with events?

A discrete event with the condition `t == c`, such as `(t == 2.0) => [X => X + 1.0]`, only
fires in a Catalyst simulation if the ODE solver steps to `t = c`, which requires
`tstops = c` to be passed to `solve`. In the exported SBML model, the event always fires, as
SBMLImporter adds the stop time automatically. The warning is therefore a reminder that the
Catalyst model must be simulated with `tstops = c` to agree with the SBML model.

The warning is not given if `c` is in the model tstops (`@tstops 2.0` in the DSL). It can
also be avoided by writing the event as a preset-time event (`[2.0] => [X => X + 1.0]`),
which Catalyst always fires.

## Do other SBML tools simulate the exported model as Catalyst?

For deterministic (ODE) simulations, yes. The kinetic law of every reaction is its Catalyst
ODE rate law, so any tool that follows the SBML specification simulates the exported model
as Catalyst.

For stochastic (jump) simulations, it depends on the tool. If a substrate has a
stoichiometry larger than one, Catalyst uses a jump propensity that differs from the ODE
rate law, e.g. `k*X*(X-1)/2` instead of `k*X^2/2` for `k, 2X --> Y`. SBMLImporter.jl (and,
for example, COPASI) recovers the Catalyst propensity from the exported kinetic law, while
some tools, such as libRoadRunner and GillesPy2, use the kinetic law directly as the
propensity. In these tools, stochastic simulations of such reactions therefore differ
slightly from Catalyst, although the difference is negligible for large molecule numbers.
