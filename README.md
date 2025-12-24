# Prolonged autoinflammation in multisystem inflammatory syndrome in children (MIS-C)
code necessary to reproduce the main analyses published in:

Cooperative molecular mimicry drives prolonged autoinflammation in multisystem inflammatory syndrome in children (2026)

HE Randolph, A Richardson, S Buta, J Samuels, NN Brodsky, CL Lucas, R Trachtman, and D Bogunovic

# General dependencies
R (tested in versions 4.0.3)

gcc or LLMV (tested with Apple clang version 14.0.3 (clang-1403.0.22.14.1))

# Usage
1. place the folder `inputs`, available for download on Zenodo (10.5281/zenodo.17362550), in the desired working directory
2. place the folder `main_analyses` in the same working directory
3. check individual dependencies at the header of each script stored in `main_analyses`, and install the necessary CRAN and Bioconductor packages
4. change the working directory in the script to your desired working directory
```
current = [desired working directory]
```
5. run the scripts stored in `main_analyses` in R -- if `main_analyses` and `inputs` are located in the same directory, results will populate in a folder named `outputs`