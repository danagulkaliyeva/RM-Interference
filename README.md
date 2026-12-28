# RM-Interference

This is the group project.
Our topic is Causal Inference with Interference.

Questions:


Tasks:
5. Make sure all code is working
6. Make the p-val simulation efficient, especially for joint test
2. Produce the necessary graphs for the analysis
1. Add/update clear READ.me files, especially the main READ.me
3. Add from Durdona's commits if needed
4. Make all the code files readable to a human

# Randomization Tests under Interference

Simulation code for a research project on conditional randomization tests under interference. The repository has two active designs:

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
│   ├── power_size_graph.png      # Saved figure, if retained
│   └── Test1.R                   # Optional exploratory script 
└── extension/
    ├── README.md                 # Three-stage design, tests, commands, limitations
    ├── village_functions.R       # Population, assignment, focal selection, p-values
    ├── village_simulation.R      # Size/power runs and village curve
    ├── Working_examples.R        # Hand-constructed examples 
    ├── village_rejection_rates.csv
    └── village_rejection_curve.png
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

The extension simulation can be computationally expensive: it uses an outer Monte Carlo loop of `R` experimental assignments and an inner loop of `B` conditional randomization draws for each p-value. Reduce `R` and `B` while debugging.
