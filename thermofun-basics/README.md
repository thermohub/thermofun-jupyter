# ThermoFun basics

Short notebooks for the next release of ThermoFun, one topic in each. They run in this order, and each also runs alone.

Each link opens the notebook on [mybinder](https://mybinder.org).

| Notebook | What you learn |
|---|---|
| [1. Your first calculation](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F01-first-calculation.ipynb) | Calculate a substance, a reaction and water, read a result, add an uncertainty, see how a result is calculated. |
| [2. Load data](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F02-load-data.ipynb) | Load a database in the old or the new format, look at its records, choose records by a rule, write your own data, check it, add data, change a value. |
| [3. Change the models](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F03-change-models.ipynb) | Which models there are, how the methods of a record combine, change the model or a parameter of a record, implementations, options, conventions, use a model alone. |
| [4. Where the files are](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F04-where-the-files-are.ipynb) | Databases, the constants of the models, physical constants, your own folders, and which data a calculation used. |
| [5. Batch calculations](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F05-batch-calculations.ipynb) | A batch setup block by block from the template `blank`: conditions, results, engine, output; the numbers, how a result was made, and the comparison of two models and two databases. |
| [6. Batch templates](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F06-batch-templates.ipynb) | Use, change and combine the batch templates, compare models and databases, start a setup from templates, make your own. |
| [7. Fit parameters](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/dev-v2?labpath=thermofun-basics%2F07-fit-parameters.ipynb) | Fit a parameter of a mineral to measured heat capacities, with exact derivatives. |

## Where they come from

These notebooks are copies of the [tutorials of ThermoFun](https://github.com/thermohub/thermofun/tree/v2/docs/tutorials). There they run at each build of the documentation, so they always match the code. Do not edit the copies here: change the tutorial in ThermoFun, then copy again:

```
python get-tutorials.py                     # from GitHub, branch master
python get-tutorials.py --ref <tag>         # the tutorials of another release
python get-tutorials.py --from <clone>      # from a local clone of ThermoFun
python get-tutorials.py --execute           # also run them, to keep the outputs
python get-tutorials.py --binder-ref master  # the branch the binder links open (default: the branch of this checkout)
```

The script needs `jupytext`, and `--execute` also needs `nbconvert`. It also copies the data that the notebooks read: `aq17-thermofun.json`, `minimal.yaml` and `mineral-methods.yaml`.

## What you need

These notebooks need the ThermoFun of the branch [`v2`](https://github.com/thermohub/thermofun/tree/v2), which will be released as ThermoFun 1.0.0. They do not run with an earlier release, such as the one that `environment.yml` installs today.

**Important, binder:** the links open the notebooks on mybinder, which builds from `environment.yml` of this repository. Until that file installs ThermoFun 1.0, the notebooks open there but do not run. When ThermoFun 1.0 is released: set `thermofun >=1.0` in `environment.yml` (and `environment.devenv.yml`), merge this branch into `master`, run `python get-tutorials.py --ref <release tag> --binder-ref master --execute`, commit, then open one binder link and run the notebooks.

Build it as [Install from source](https://github.com/thermohub/thermofun/blob/v2/docs/how-to/install-from-source.md) says. The notebooks also use `pandas` and `matplotlib`, and the last one `scipy`.

The version of the library and the version of the data format are two different numbers. The library becomes 1.0.0. The new data format is version 2, and it is the format of `minimal.yaml`. The old format still loads.

The notebooks write their files to `output/`, which git ignores.

## Results that changed in the other notebooks

The other notebooks of this repository were run again with this ThermoFun. Two kinds of numbers differ from the release before. Both were errors in the old results.

| Where | Before | Now | Why |
|---|---|---|---|
| `008_chemicalfun_generate_reactions` and `08_complex_reactions`: log K of a reaction with a gas (CH4, CO, CO2) at `P = 0` | about -43300 | 39 to 116 | `P = 0` means the saturation pressure, and the old code used a pressure of 0 for the gas term. |
| `001-how-to-calculate-properties-substance-reaction`: Cp of Ca+2 at 473 K and 2000 bar | -29.72 J/(K mol) | -30.58 J/(K mol) | A third derivative of the HGK water model was wrong. Cp now equals T dS/dT. This reaches the Cp of all solutes with this water model. |

## More

The [guides of ThermoFun](https://github.com/thermohub/thermofun/blob/v2/docs/index.md) have all the settings.
