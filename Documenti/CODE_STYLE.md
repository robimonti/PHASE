# PHASE code style

These rules keep the code base readable as it grows. Apply them to new code
and to any file you touch.

## MATLAB functions

Every function starts with a help block that `help` and `doc` can display:

```matlab
function [project, p] = create(projectRoot, name)
%CREATE Create a new, empty PHASE project folder.
%   [PROJECT, P] = phase_project.create(PROJECTROOT) creates ...
%   [PROJECT, P] = phase_project.create(PROJECTROOT, NAME) also ...
%
%   Outputs:
%     project - Manifest struct saved as phase-project.json.
%     p       - Project paths, as returned by phase_project.paths.
%
%   Notes on side effects, errors or assumptions.
%
%   See also phase_project.open, phase_project.paths.
```

- **First line (H1):** `%NAME` in capitals, then one sentence saying what the
  function does. Keep it under about 75 characters.
- **Calling forms:** one paragraph per supported call, with the arguments
  in capitals, as MATLAB's own help does.
- **Inputs / Outputs:** list them when their meaning, units or accepted
  values are not obvious from the name.
- **Notes:** files read or written, error identifiers, and anything a caller
  must know (for example "never overwrites an existing project").
- **See also:** related functions.

Local helpers at the end of a file and private class methods need at least
the H1 line; add more only when the behaviour is not obvious.

Inside a function, add a short comment before each logical block that is
not self-explanatory. Comments explain *why* or *what*, not *how*.

## Class files

- Document the class right after `classdef`: purpose, constructor calls and
  how it fits with the rest of PHASE.
- Group properties by role, with a `% --- Role ---` divider and a trailing
  comment for each property whose meaning is not obvious.
- Order methods as: public interface (constructor first, `delete` last),
  then private methods grouped by role under `%% Section` headers.
- Local functions after `end` of the class go under a `%% Local helpers`
  header.

## Python and JavaScript

- Python: a module docstring, and a docstring for every public function
  (summary line, then arguments, return value and raised errors when useful).
- JavaScript: a JSDoc block (`/** ... */`) for every function, with
  `@param` and `@returns` where the types are not obvious.

## Language

Code, comments and identifiers are written in English.
