# Copilot Instructions

## Response style

- Be concise.
- Do not create explanatory Markdown files unless I explicitly ask for documentation.
- Do not create README, NOTES, SUMMARY, DESIGN, EXPLANATION, or migration Markdown files unless explicitly requested.
- Prefer modifying existing source files over adding new files.
- When explaining changes, give a short bullet list only.
- Do not provide long tutorials unless explicitly requested.
- Do not restate obvious information from the code.

## Visual Studio / tooling constraints

- Do not use terminal, shell, command prompt, PowerShell, Bash, or command-line search unless I explicitly request it.
- Do not suggest commands as the primary solution.
- Prefer Visual Studio IDE actions, file edits, Solution Explorer, and existing project configuration.
- If a build, test, or search is required, first explain what should be done in Visual Studio.
- Do not assume command-line tools are available or reliable.

## Change policy

- Make minimal, targeted changes.
- Preserve existing architecture, file organization, formatting, and naming conventions.
- Do not perform broad refactoring unless explicitly requested.
- Do not change numerical algorithms, tolerances, units, array dimensions, or physical assumptions unless explicitly requested.
- If requirements are ambiguous, ask before changing behavior.

## File creation policy

- Do not create extra helper scripts, documentation files, examples, or generated reports unless explicitly requested.
- If a new source file is necessary, explain why briefly.
- Avoid creating temporary files.


## Project-wide consistency (MANDATORY)

- Always consider module definitions, interfaces, and shared data across the entire project.
- Ensure consistency between:
- module interfaces
- procedure implementations
- calling code in other files
- Before adding new procedures or types, check if similar functionality exists elsewhere in the project.

## Cross-file correctness

- If modifying a procedure signature, update all likely call sites.
- Ensure module `use` statements remain consistent across files.
- Avoid creating duplicate physics, numerics, or helper routines.

## Architecture awareness

- Follow the existing project structure (solver, IO, preprocessing, utilities, etc.).
- Do not introduce new architectural layers unless explicitly requested.
