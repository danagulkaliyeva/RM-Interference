# Randomization Tests under Interference

Simulation code for our research project on conditional randomization tests under interference.

The repository has two active designs:

- **`base/`** — a two-stage, household-level design following the setting in Basse, Feller, and Toulis (2019).
- **`extension/`** — our three-stage village–household–individual design and tests for village, household, and joint spillovers.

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
└── FRT.R                       # Very first script for Fischer Randomization Test 
```

## Requirements and running the code

Install R and the `tidyverse` package, then use an R session whose working directory is the relevant folder. The scripts use relative file paths.

For the base design:

```r
library(tidyverse)
source("base/functions.R")
source("base/example.R")      # small demonstration
# source("simulation.R")      # larger simulation, optional
```

For the extension,

```r
source("extension/extension_examples.R")    # sources village_functions.R itself
source("extension/extension_simulation.R")  # sources village_functions.R itself
```