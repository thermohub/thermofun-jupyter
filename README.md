# thermofun-jupyter
ThermoFun examples using Jupyter notebooks. They need ThermoFun 2.0 or later.

## Try ThermoFun in your browser

Using Jupyter Lab Notebooks and Binder

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/thermohub/thermofun-jupyter/master)

Wait until the Jupyter Lab server starts (the first start after a change of this repository takes some minutes), then open [how-to-use-thermofun-examples.ipynb](how-to-use-thermofun-examples.ipynb) and follow its links.

More information on Jupyter Notebooks: [Jupyter Documentation](https://jupyter.readthedocs.io/en/latest/index.html)

## Run ThermoFun locally

Run Jupyter Notebooks examples/tutorials on jupyter notebook/lab running locally on your computer. For this you first need to have [Conda](https://conda.io/docs/) or [Miniconda](https://conda.io/miniconda.html) installed (follow the instructions on their websites).

In the Linux/MacOS terminal / windows conda command prompt or terminal change to the folder `thermofun-jupyter` (your clone of this repository) and execute the following commands: 

```
conda env create -f environment.yml
conda activate thermofun-jupyter
``` 

First command will create the `thermofun-jupyter` conda environment with all the necessary libraries to run thermofun and associated codes, thermohubclient, chemicalfun, etc. The second command activates the environment; your terminal line then shows `(thermofun-jupyter)`. The environment includes Jupyter Lab.

To start Jupyter Lab, execute:

```
jupyter lab
```

`xgems` is not part of this environment, because it was not made for ThermoFun 2 (xgems 2.2.2 needs ThermoFun older than 1). The one notebook that uses it, `applications/discretize_cashplus.ipynb`, has an environment of its own, which mybinder does not build:

```
conda env create -f applications/environment-xgems.yml
conda activate thermofun-jupyter-xgems
```

## ThermoFun examples

Start with [how-to-use-thermofun-examples.ipynb](how-to-use-thermofun-examples.ipynb): it lists the ThermoFun basics and the how-to examples.

| Folder or file | What is in it |
|---|---|
| [thermofun-basics](thermofun-basics/README.md) | Short notebooks on ThermoFun 2, one topic in each. |
| [how-to-use-thermofun-examples](how-to-use-thermofun-examples) | Calculations, batches, databases, own data, uncertainties, reactions, export to PHREEQC, water. |
| [thermohubclient](thermohubclient) | Get data from ThermoHub. |
| [applications](applications) | Export of data and reactions (CHESS, PHREEQC, SOLTHERM grid); discretization of the CASH+ solid solution (needs `xgems`). |
| [gold2023workshop](gold2023workshop), [gold2021workshop](gold2021workshop) | Workshop exercises. The `clean` notebooks have blanks to fill in; the `solved` ones are complete. |
| [thermofun-interactive.ipynb](thermofun-interactive.ipynb) | Choose a database, substances and conditions with widgets. |
| [databases](databases) | Database files that the examples load. |

Some examples get data from the ThermoHub server, so they need a network connection.

More about ThermoFun: the [documentation](https://thermohub.github.io/thermofun/) and the [repository](https://github.com/thermohub/thermofun). If you have code from an earlier release, read [Migrate from the old API](https://thermohub.github.io/thermofun/how-to/migrate-from-the-old-api.html).
