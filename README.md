
---

### Note:

If you are working with a *Claude* agent or any other agent to build onto this repo, point your agent to Set_Claude to get started. The folder contains all reference files and progress reports needed for an agent to pick up from where we have left off.

More importantly, it has the file, **sync_agent.md**, which essentially sets up your agent to understand the work flow of this repository. This step saves you LLM tokens, given the agent only reads one file, over scanning the entire directory.

---


**Hi!**

This repo develops a simulated environment for Nepal to study concentration profiles over a finite grid. You may choose to extend/ change your region of interest based on the needs of your study. The core mechanism of the simulation is the finite differences method -- central differences, with a core finite-volume solver paired with forward-Euler time steps.

If you are a complete beginner to Atmospheric Simulations, I recommend getting started with the article, *(Stockie, 2011)*.

### Terminal Commands to use:

How to use it
1. **Copy:**     cp data/config/manual.toml data/config/my_run.toml   (then change [run] label)
2. **Forcing:**   uv run python -m tools.cds_pull data/config/my_run.toml --all      (needs a CDS API key, see below)
3. **Static:**    uv run python -m tools.fetch_static data/config/my_run.toml         (land cover + population, no key)
4. **Check:**     uv run python -m airquality.layer2d.config data/config/my_run.toml
5. **Run:**       uv run python -m airquality.layer2d.run data/config/my_run.toml
6. **Watch:**   uv run python -m airquality.layer2d.viewer outputs/runs/<label>

### Configuration set up --> .toml
To get started, define, or choose a .toml file in data/config/*.toml and run it with one of the commands above. Refer to manual.toml when defining a new configuration file. All DEM files for Nepal have been saved, but the data is incomplete, please allow your agent to extract the specific area DEM you want to work on.

### Downloading ERA5 data for specific time
Set up your key first in cds_key/.cdsapirc, you will need to set this up; here's how. Copy the cds_key/.cdsapirc.example file, and create your own file named .cdsapirc in the directory. If you wish to use a different name, please update the .gitignore file so that your API key is not shared to anyone else.