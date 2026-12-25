# Examples of prepared templates

Each directory in `examples/` contains a complete calculation for the program
[`instantiate`](../tools/instantiate/README.md), which builds `data` from a template with
symbolic matrix elements, without `nrginit` or `nrginit++`.

| Directory | Model |
| --- | --- |
| `Anderson` | Anderson model, symmetry `QS`, $\epsilon_d=-0.03$, $U=0.1$, $\Gamma=0.01$ |
| `Anderson-epsilon=0` | The same with $\epsilon_d=0$ |
| `Anderon-Holstein` | Anderson–Holstein model with up to three phonons |

| Subdirectory | Content |
| --- | --- |
| `inst` | The calculation with `adapt` and `instantiate`: template, tabulated hybridization `Delta.dat`, and script `run` |
| `ref.adapt` | The same tabulated hybridization, initialized with `nrginit` and Mathematica |
| `ref` | Flat band given by `Gamma`, initialized with `nrginit` and Mathematica |

`inst` contains the results in `calc`. They agree with those of `ref.adapt` within the numerical accuracy.
The results in `ref` differ slightly, because the flat band is discretized without a table.

For new calculations use `nrginit++`, which can also
[produce templates](../docs/docs/nrginit-workflow.md#reusable-templates).
