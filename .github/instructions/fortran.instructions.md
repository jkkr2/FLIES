---
applyTo: "**/*.f90,**/*.F90,**/*.f08,**/*.F08,**/*.for,**/*.f,**/*.inc"
---

# Fortran Project Instructions

## Language standard (MANDATORY)

- Use Fortran 2008 or newer language features by default.
- Prefer Fortran 2018 features if they improve clarity and are widely supported by major compilers.
- Do not generate legacy Fortran 77 style code unless explicitly required.
- Do not introduce implicit typing or fixed-form style in new code.

## Required modern features

- Always use `implicit none`.
- Use modules instead of COMMON blocks.
- Use `allocatable` arrays instead of static memory unless required.
- Prefer assumed-shape / deferred-shape arrays over explicit-shape arrays.
- Use `iso_fortran_env` for kind definitions (`real64`, etc.).
- Use `do concurrent` where appropriate and safe.
- Use `procedure`, `interface`, and explicit interfaces instead of external procedures.
- Use intrinsic modules (`iso_c_binding`, `ieee_arithmetic`) where applicable.

## Explicitly avoid

- COMMON blocks
- EQUIVALENCE
- Arithmetic IF
- Assigned GOTO
- Hollerith constants, if not needed to fullfill export standards (e.g. IGES / IGS)
- Implicit typing
- Obsolete intrinsics or deprecated constructs

## Code style

- Preserve existing project formatting and naming conventions.
- Use free-form source for new code.
- Keep line length reasonable (typically <= 120 chars unless project differs).
- Prefer descriptive variable names unless the project standard differs.
- Sort variables and parameters in a logical order. Start with this order:
  - first input parameters, then local variables, then output parameters
  - logical, character, integer, real and complex variables
  - normal variables before arrays
  - parameters before non-parameters
  - normal variables before allocatable variables

## Numerical and scientific code

- Preserve numerical behavior exactly unless explicitly requested otherwise.
- Do not change floating-point precision, kind parameters, tolerances, convergence criteria, or ordering of operations.
- Do not alter physical models, units, coordinate systems, or assumptions.
- Avoid transformations that may affect reproducibility or compiler optimizations.

## Performance

- Avoid unnecessary allocations inside loops.
- Preserve memory layout and loop ordering unless explicitly improving performance.
- Prefer clear array operations only if they do not degrade performance.

## Build and IDE behavior

- Do not use terminal, shell, PowerShell, Bash, or command-line tools unless explicitly requested.
- Do not suggest command-line searches or scripts.
- Prefer Visual Studio IDE workflows (build, edit, navigation, solution configuration).

## Output style

- Be concise.
- Do not create Markdown documentation files.
- Show only relevant code changes.
- Avoid long explanations unless explicitly requested.
