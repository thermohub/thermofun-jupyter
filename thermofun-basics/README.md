# ThermoFun basics

Short notebooks for the next release of ThermoFun, one topic in each. They run in this order, and each also runs alone.

| Notebook | What you learn |
|---|---|
| [1. Load data and make an engine](01-initialize.ipynb) | Load a database in the old or the new format, look at its records, choose records by a rule, check the data, add data, make an engine. |
| [2. Calculate properties](02-calculate.ipynb) | Calculate a substance, a reaction and water, read a result, see how it is calculated. |
| [3. Change the models](03-change-models.ipynb) | Which models there are, change the model or a parameter of a record, implementations, options, conventions, use a model alone. |
| [4. Where the files are](04-where-the-files-are.ipynb) | Databases, the constants of the models, physical constants, your own folders, and which data a calculation used. |
| [5. Templates](05-templates.ipynb) | Use, change and combine the templates of tables, keep a setup in a file, make your own. |
| [6. Output tables](06-output-tables.ipynb) | Units, digits, layouts and formats, how a table was made, what happens when a value cannot be calculated. |
| [7. Batch calculations](07-batch-calculations.ipynb) | `ThermoBatch` by hand, grids, rules, a batch from a template or a setup. |

## What you need

These notebooks need the ThermoFun of the branch [`v2`](https://github.com/thermohub/thermofun/tree/v2), which will be released as ThermoFun 1.0.0. They do not run with an earlier release, such as the one that `environment.yml` installs today.

Build it as [Install from source](https://github.com/thermohub/thermofun/blob/v2/docs/how-to/install-from-source.md) says. The notebooks also use `pandas` and `matplotlib`.

The version of the library and the version of the data format are two different numbers. The library becomes 1.0.0. The new data format is version 2, and it is the format of `my-data.yaml`. The old format still loads.

The notebooks write their files to `output/`, which git ignores. The numbers shown come from `aq17-thermofun.json` of `../databases`, and the lines that say how a table was made show version 0.7.3, the number of the branch before the release.

## More

The [guides of ThermoFun](https://github.com/thermohub/thermofun/blob/v2/docs/index.md) have all the settings.
