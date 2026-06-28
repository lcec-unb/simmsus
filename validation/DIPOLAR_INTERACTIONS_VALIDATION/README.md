# SIMMSUS Magnetization Validation Test

## Overview

This validation case is intended to verify the ability of SIMMSUS to reproduce the well-known equilibrium magnetization behavior of a colloidal suspension of magnetic particles as a function of the particle volume fraction.

The numerical results obtained with SIMMSUS are compared against the asymptotic predictions of:

- The classical linear Langevin model
- Ivanov & Kusnetsova (2001) asymptotic models

The comparison is automatically performed through a volume fraction sweep and a post-processing routine that generates a validation plot.

---

## Running the Validation

### Step 1 – Copy the Executable

After compiling SIMMSUS, copy the executable file

```bash
simmsus.ex
```

to the present validation directory.

---

### Step 2 – Run the Volume Fraction Sweep

The validation script automatically performs simulations for volume fractions ranging from 0.01 to 0.20.

Execute:

```bash
./volume_fraction_sweep.sh
```

If the script does not have execution permission, run:

```bash
chmod +x volume_fraction_sweep.sh
./volume_fraction_sweep.sh
```

---

### Step 3 – Wait for the Simulations to Finish

Depending on the computational resources available, the complete set of simulations may require anywhere from a few hours to several days to run.

After completion, the directory will contain folders similar to:

```text
phi_0.01
phi_0.02
phi_0.03
...
phi_0.20
```

Each folder contains the results corresponding to a particular particle volume fraction.

---

## Post-Processing

Once all simulations have finished, execute:

```bash
./postprocess.sh
```

The script will:

1. Read the file `magnetization.plt` from each volume fraction folder.
2. Compute the temporal average of the final instants of each file.
3. Compute the corresponding statistical uncertainty.
4. Generate the file:

```text
simmsus_magnetization.dat
```

5. Create the validation figure:

```text
magnetization_validation.png
```

The resulting plot compares the SIMMSUS predictions with the Langevin and Ivanov and Kusnetsova (2001) asymptotic predictions.

---

## Cleaning the Validation Directory

To remove all generated post-processing files, execute:

```bash
./Allclean.sh
```

By default, this script removes only the files generated during post-processing.

If you also want to remove all simulation folders (`phi_*`), add the following line to the end of `Allclean.sh`:

```bash
rm -r phi_*
```

Use this option carefully, as it permanently removes all simulation results.

---

## Expected Output

A successful validation should generate:

```text
simmsus_magnetization.dat
magnetization_validation.png
```

The numerical predictions should follow the expected trend of increasing the magnetization with respect to the particle volume fraction increases in the validity range of the asymptotic theories used for this validation.
