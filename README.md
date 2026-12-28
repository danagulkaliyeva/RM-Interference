Simulation code for a research project on conditional randomization tests under interference.

Questions:

Tasks:
1. Make sure all code is working (extension seems fine now)
2. Make the p-val simulation efficient, especially for joint test
3. Update the second graph for the analysis and time allowing make both graphs bigger and prettier for the paper
4. Update base/READ.md
5. Add from Durdona's commits if needed
6. Make all the code files readable to a human
7. check test1.R 

# Randomization Tests under Interference

The repository has two active designs:

- **`base/`** — a two-stage, household-level design following the setting in Basse, Feller, and Toulis (2019).
- **`extension/`** — the group's three-stage village–household–individual design and tests for village, household, and joint spillovers.

These scripts implement the procedures in the respective designs.

## Repository map

```text
.
├── README.md
├── base/
│   ├── README.md                 # Design, commands, limitations
│   ├── functions.R               # Two-stage design and Monte Carlo test
│   ├── example.R                 # One-experiment examples
│   ├── simulation.R              # Size/power simulation
│   └── power_size_graph.png      # Saved figure
├── extension/
|   ├── README.md                 # Three-stage design, tests, commands, limitations
|   ├── extension_functions.R     # Population, assignment, focal selection, p-values
|   ├── extension_simulation.R    # Size/power runs and village curve
|   ├── extension_examples.R      # Hand-constructed examples 
|   └── results/
└── Test1.R                       # Optional exploratory script 
```

## Requirements and running the code

Install R and the `tidyverse` package, then use an R session whose working directory is the relevant folder. The scripts use relative file paths.

For the base design:

```r
setwd("path/to/repository/base")
library(tidyverse)
source("functions.R")
source("example.R")      # small demonstration
# source("simulation.R")  # larger simulation, optional
```

For the extension,

```r
setwd("path/to/repository/extension")
source("village_simulation.R")  # sources village_functions.R itself
```