# Water MD Simulations
## Running on a Cluster
For cluster runs, use the provided SLURM submission script.

From the water_MD directory, submit the job using:
```bash
sbatch Submit_scripts/water.sh
```
## Running on a Local Machine

From the water_MD directory, submit the job using:
```bash
python Input/water.py --forcefield * --pressure * --output Output/*/*bar
```
Forcefield options: `--forcefield` = `riley` or `tip3p_orig`
Pressure: Input in bar