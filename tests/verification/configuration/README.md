# Configuration failure verification

## Purpose

A faulty `.qmom` file must be refused by `load_qmom(...)` or
`load_cqmom_prepared(...)` with an error that names the file and the cause, and
no case may be returned that a caller could go on to use
([Configuration and output](../../../docs/developer/configuration_and_output.md#parser-structure)).

## Cases

`verification_configuration_<fixture>` loads one fixture holding one
deliberate fault:

- `malformed_syntax`\*: the section header `[phase_space` is not closed;
- `qmom_invalid_adaptive`\*: `adaptive = yes`;
- `qmom_missing_moments`: neither `[moments]` nor an `[initial]` distribution
  or mixture;
- `qmom_insufficient_moments`: three moments for two nodes;
- `qmom_invalid_family`\*: `qmom_family = hyperbolical`, a misspelling;
- `qmom_hyperbolic_insufficient_moments`: four moments for the hyperbolic
  family with node count two, which reads five;
- `qmom_hyperbolic_abscissa_bounds`\*: `support_lower` and `support_upper` with
  the hyperbolic family, reported at the line of `support_lower`;
- `qmom_chyqmom_family`\*: `qmom_family = chyqmom`, which declares CQMOM
  coordinates that CHyQMOM reconstructs together;
- `cqmom_invalid_vandermonde_solver`\*: `solver = structured`;
- `cqmom_missing_phase_space`: no `[phase_space]` section;
- `cqmom_invalid_conditioning_order`\*: `conditioning_order = 0, 0`;
- `cqmom_incomplete_tensor`: $M_{1,1}$ is missing;
- `cqmom_invalid_family`\*: `qmom_family = classical, hyperbolical`, a
  misspelt family name;
- `cqmom_hyperbolic_abscissa_bounds`\*: bounds on the hyperbolic coordinate,
  reported at the line of `support_lower`;
- `cqmom_hyperbolic_insufficient_moments`: extent 4 on a hyperbolic axis with
  node count two, whose moment of order 4 is missing;
- `cqmom_chyqmom_one_coordinate`\*: `qmom_family = classical, chyqmom`, one
  chyqmom coordinate instead of two or three;
- `cqmom_chyqmom_not_last`\*: `qmom_family = classical, chyqmom, chyqmom` with
  `conditioning_order = 1, 2, 0`, chyqmom coordinates before the classical one,
  reported at the line of `qmom_family`;
- `cqmom_chyqmom_hyperbolic_parent`\*: `qmom_family = hyperbolic, chyqmom,
  chyqmom`, a coordinate before the chyqmom coordinates that is not classical;
- `cqmom_chyqmom_abscissa_bounds`\*: bounds on a chyqmom coordinate, reported
  at the line of `support_lower`;
- `cqmom_chyqmom_fixed`\*: `adaptive = false` with two chyqmom coordinates,
  reported at the line of `adaptive`.

Each case checks that loading fails, that no value is returned, and that the
error contains the file path and a fragment of the expected message; checking
failure alone would let an unrelated error pass. For the fixtures marked \*,
the error must read `<file>:<line>: ...` with the line of the fault, or of the
key named above where the fault involves two keys.

## Tolerances

None: every check is exact.

## Reproduce

```bash
ctest --test-dir build-tests -R '^verification_configuration_' --output-on-failure
```

See [Building and running](../../../docs/developer/testing.md#building-and-running).
