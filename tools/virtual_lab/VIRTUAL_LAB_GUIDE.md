# Virtual Lab Guide: 0-D FABM Experiments with pyfabm

## Overview

The virtual lab is a collection of Python-based tools for running **0-dimensional (0-D) FABM experiments** using PyFABM. It provides a simplified environment to study phytoplankton, zooplankton, detritus, and other DRAMA biogeochemical groups under controlled, constant environmental conditions—simulating laboratory culture chambers or chemostats.

**Key features:**
- **0-D (single grid cell)** with no spatial variation or benthic processes
- **Constant environment** (temperature, light, salinity, pressure, wind)
- **Nutrient-replete dilution culture**: semi-continuous chemostat-style experiments
- **Fast execution** compared to full 3-D GOTM runs
- **Parameter attribution**: local elasticity analysis (±10% parameter perturbations)
- **Multiple organism groups**: supports all DRAMA phytoplankton (P1–P5), zooplankton (Z4, Z5), detritus feeders, and other modules

---

## Table of Contents

1. [Quick Start](#quick-start)
2. [Core Components](#core-components)
3. [How to Use](#how-to-use)
4. [Experimental Modes](#experimental-modes)
5. [Technical Details](#technical-details)
6. [Examples by Group](#examples-by-group)
7. [Troubleshooting](#troubleshooting)

---

## Quick Start

### Prerequisites

- **PyFABM**: built from the repository with FABM, ERSEM, and DRAMA modules
- **Python 3.7+** with numpy, pandas, pyyaml
- A valid FABM configuration **yaml file** (e.g., `fabm_v27.yaml` from `setups/WE12/`)

### Basic Workflow

1. **Create a 0-D FABM config** from your base yaml:
   ```bash
   cd virtual_lab
   python -c "from make0d import make0d; make0d('path/to/base/fabm.yaml', ['P1', 'P2'], 'phy0d.yaml')"
   ```

2. **Run an experiment** (e.g., growth curves for diatoms and greens):
   ```bash
   cd diatoms_greens
   python dg_experiments.py ../../../setups/WE12/fabm_v27_zph_kgl.yaml results si
   ```

3. **Analyze results** in the output folder (e.g., `results/si_curve.csv`).

---

## Core Components

### 1. `make0d.py` – Configuration Builder

**Purpose**: Convert a full GOTM-based FABM yaml into a simplified 0-D version.

**Function signature:**
```python
def make0d(base, keep, out=None, extra_pools=()):
    """
    Args:
        base (str): Path to base FABM yaml (from GOTM setups).
        keep (list): Group names to retain (e.g., ['P1', 'P2', 'P3', 'P4', 'P5']).
        out (str, optional): Output file path. If None, returns dict only.
        extra_pools (tuple): Additional pools to include (e.g., ('R3', 'R8')).
    
    Returns:
        dict: FABM configuration dictionary.
    """
```

**What it does:**
- Extracts phytoplankton and specified groups from the base yaml
- **Automatically includes** pelagic nutrient pools: `N1` (DIP), `N3` (NO₃⁻), `N4` (NH₄⁺), `N5` (Si), `O2` (DO), `O3` (DIC/carbonate system), `Allelo1` (allelochemicals)
- **Removes:**
  - Benthic modules and deposition targets
  - Air-sea CO₂ exchange (`O3/iswASFLUX = 0`)
  - Nutrient sinking parameters
- **Keeps:** Phytoplankton coupling to pelagic pools, intra-group interactions

**Example:**
```python
from make0d import make0d

# Keep all 5 phytoplankton groups + zooplankton
make0d('fabm_v27.yaml', 
       keep=['P1', 'P2', 'P3', 'P4', 'P5', 'Z4', 'Z5'],
       out='phy0d.yaml',
       extra_pools=['R3', 'R8'])  # Detritus pools if needed
```

---

### 2. `lab.py` – Virtual Lab Environment

**Purpose**: Wrapper around PyFABM for easy state management, parameter changes, and integration.

#### Class: `Lab`

```python
class Lab:
    def __init__(self, yaml_file):
        """Initialize model; pyfabm runs with output suppressed."""
```

**Key methods:**

| Method | Purpose |
|--------|---------|
| `env(T=20, PAR=100, S=0.2, wind=3)` | Set constant environment (temp, light, salinity, wind) |
| `setpar(name, value)` | Change one parameter (triggers FABM re-initialization) |
| `setp(**kw)` | Change multiple parameters at once |
| `rates(y=None)` | Return state derivatives (d/dt in mol/m³/s or mg/m³/s) |
| `diag(name)` | Fetch diagnostic variable (e.g., 'P1/mu' = growth rate) |
| `run(days, y=None, dt=600, hold=(), save_every=None)` | Euler-integrate; hold = nutrient indices to keep constant |
| `reset_params()` | Restore all parameters to baseline values |

**Key attributes:**
- `self.m`: underlying pyfabm.Model
- `self.sv`: dict mapping state variable names → indices
- `self.dv`: dict of diagnostic variables
- `self.par`: dict of parameters
- `self.dep`: dict of environmental dependencies (temperature, PAR, etc.)
- `self.y0`: initial state vector
- `self.p0`: baseline parameter values

**Example:**
```python
from lab import Lab

L = Lab('phy0d.yaml')
L.env(T=22., PAR=40., S=0.2)  # Set constant environment
y = L.y0.copy()
y[L.sv['N1/p']] = 1.0  # Set DIP = 1 mmol/m³
y, traj = L.run(10, y=y, hold=[L.sv['N1/p']])  # Run 10 days, hold DIP constant
print("P1 growth rate:", L.diag('P1/mu'))  # Get P1 specific growth (1/d)
```

#### Helper: `acclimated_growth()`

```python
def acclimated_growth(L, groups, T=20., PAR=100., N1p=1.0, N3n=30., 
                      N4n=2., N5s=40., DIC=1800., TA=1780.,
                      days=12, dt=600., c_start=5.0, avg_days=3, extra=()):
    """
    Semi-continuous dilution culture (chemostat simulation).
    
    Returns:
        (mu_dict, diag_dict): 
            - mu_dict: {group: specific_growth_rate (1/d)}
            - diag_dict: diagnostic variables at run end
    """
```

---

### 3. Zooplankton & Grazing: `zoo_lab.py`

**Purpose**: Specialized functions for grazing experiments where prey populations are held at fixed concentrations.

#### `acclimate_prey()`

Grows phytoplankton with fixed nutrients and daily dilution to establish acclimated quota states (chlorophyll, N:C, P:C, toxins, etc.) before introducing zooplankton.

#### `graze()`

Runs zooplankton in a "grazing chamber" with:
- Prey concentrations held constant (by group)
- Zooplankton population free to grow/decline
- Other predators at ~0
- Returns growth rate and functional response diagnostics

**Example:**
```python
from zoo_lab import build, acclimate_prey, graze

# Build yaml with phytoplankton + zooplankton
yaml_file = build('fabm_v27.yaml', 'zoo0d.yaml', zoo=('Z4', 'Z5'))
L = Lab(yaml_file)

# Acclimate prey
yprey = acclimate_prey(L, T=20., PAR=40., conc=50., days=10)

# Z4 grazing on mixed diet at different prey ratios
mu_z4, diag_z4 = graze(L, yprey, prey_conc={'P1': 10, 'P2': 20, 'P3': 15}, 
                        zoo='Z4', T=22., days=5)
print(f"Z4 growth: {mu_z4:.3f} d⁻¹")
print(f"Z4 ingestion: {diag_z4.get('ingC_p1', np.nan):.3e} mol/m³/s")
```

---

## How to Use

### Step 1: Prepare Your Base FABM Configuration

You need a valid FABM yaml file with DRAMA phytoplankton and desired modules. These are typically in:
```
setups/WE12/fabm_v27.yaml              # Base v27 config
setups/WE12/fabm_v27_zph_kgl.yaml      # With zooplankton + extras
```

Check your base yaml has the groups you want:
```bash
grep "^instances:" -A 50 fabm_v27.yaml | head -20
```

### Step 2: Create a 0-D Configuration

```python
from make0d import make0d

# Simple: just phytoplankton
make0d('fabm_v27.yaml', 
       keep=['P1', 'P2', 'P3', 'P4', 'P5'], 
       out='my_phy0d.yaml')

# With zooplankton and detritus pools
make0d('fabm_v27.yaml',
       keep=['P1', 'P2', 'P3', 'P4', 'P5', 'Z4', 'Z5'],
       out='my_zoo0d.yaml',
       extra_pools=['R3', 'R8', 'R6'])  # Detritus
```

### Step 3: Run Experiments

#### **Mode A: Acclimated Growth (Chemostat)**

Phytoplankton or zooplankton at steady state with **nutrients held constant** and **daily dilution**.

```python
from lab import Lab, acclimated_growth

L = Lab('my_phy0d.yaml')
groups = ['P1', 'P2']

# Single condition
mu, diags = acclimated_growth(L, groups, T=20., PAR=100., N1p=1.0, N3n=30.)
print(f"P1 growth: {mu['P1']:.3f} d⁻¹")

# Sweep over light
results = []
for PAR in [1, 5, 10, 40, 100, 300]:
    mu, diags = acclimated_growth(L, groups, PAR=PAR)
    for g in groups:
        results.append({'PAR': PAR, 'group': g, 'mu': mu[g]})
```

#### **Mode B: Competition (Chemostat with Dilution)**

Multi-group competition over days/weeks with both inflow and outflow (dilution):

```python
from diatoms_greens.dg_experiments import chemostat

# Build 5-group chemostat
L = Lab('my_phy0d.yaml')
df_traj = chemostat(Nin=30., Pin=30./16., T=22., D=0.2, days=200)
# df_traj['P1'], df_traj['P2'], ... evolve over 200 days
# D = dilution rate; winner emerges at different N:P ratios
```

#### **Mode C: Grazing Chamber**

Zooplankton feeding on prey at fixed concentrations:

```python
from zoo_lab import build, acclimate_prey, graze

L = Lab(build('fabm_v27.yaml', 'zoo0d.yaml', zoo=('Z4',)))
yprey = acclimate_prey(L, T=20., conc=50., days=10)

# Z4 on diatoms
mu_z4, diag = graze(L, yprey, prey_conc={'P1': 25, 'P2': 0, 'P3': 0, 'P4': 0, 'P5': 0, 'B1': 1e-6},
                    zoo='Z4', days=7)
```

#### **Mode D: Parameter Attribution (Elasticity Analysis)**

Measure how much each parameter affects a target metric (growth, N:C ratio, toxin production, etc.):

```python
# Already implemented in mcy_experiments.py:
# python mcy_experiments.py fabm_v27.yaml results attr=P5
# → attribution_P5.csv with elasticity for each parameter at ±10%
```

---

## Experimental Modes

### 1. Semi-Continuous Dilution Culture (`acclimated_growth`)

**Concept**: Laboratory chemostat with **constant nutrient supply** and **same-day dilution back to c_start**.

**How it works:**
1. Set environment (T, PAR, etc.)
2. Initialize nutrients and all groups to c_start = 5 mg C/m³
3. Each simulation day:
   - Integrate 24 hours with Euler method (Δt = 600 s default)
   - Calculate growth: μ = ln(C₁/C₀)
   - Dilute all group constituents (C, N, P, chl, etc.) back to c_start
   - Restore nutrients to their set values
4. Report mean growth over last N days (default 3)

**Use case**: Measure acclimated growth rate under different:
- Temperature, light (PAR)
- Nutrient concentration (N:P, DIP, DIN)
- pH (via DIC at fixed TA)
- Group interactions

**Assumptions:**
- Nutrients are **not limiting** (held at "replete" levels by default)
- Groups have reached **internal acclimation** (cell quota equilibrium) → valid after ~12 days
- **No grazing** (unless simulated separately)
- Homogeneous, well-mixed (0-D)

---

### 2. Free Chemostat (`chemostat`)

**Concept**: Continuous culture with **inflow of nutrients** and **outflow dilution** (D in units of day⁻¹).

**How it works:**
1. All groups start at 5 mg C/m³
2. Inflow supplies N, P, Si at set ratios; carbonate system held
3. Outflow at rate D removes everything proportionally
4. Groups evolve freely (competition); no daily reset
5. Run for 50–200 days until steady state emerges

**Use case**: Competitive community structure under different:
- N:P supply ratio
- Temperature
- Dilution rate

**Output**: Winner-take-all or coexistence depending on parameters.

**Assumption**: Resident time = 1/D → higher D = faster washout of slower growers.

---

### 3. Grazing Chamber (`graze`)

**Concept**: Zooplankton predator in a controlled prey environment.

**How it works:**
1. Acclimate prey first (phytoplankton at fixed c_prey with daily dilution)
2. Introduce zooplankton at z_start = 5 mg C/m³
3. Hold **prey concentrations constant** (re-dilute each timestep); **zoo free to grow**
4. Measure: ingestion rate, selectivity, satiation, temperature/pH effects

**Use case**: 
- Functional response (ingestion vs. prey conc)
- Prey selectivity (which phytoplankton preferred?)
- Quality effects (toxin avoidance, nutrient content)
- Temperature dependence

**Key assumption**: **Prey reservoir is infinite** (or externally replenished) → isolates predator response from bottom-up limitation.

---

### 4. Parameter Attribution / Elasticity

**Concept**: Local sensitivity analysis: change each parameter ±10%, measure effect on target metric.

**How it works:**
1. Run baseline conditions → record target (e.g., growth rate, N:C, toxin)
2. For each parameter:
   - Set param → 90% of baseline
   - Run conditions → record metric
   - Set param → 110% of baseline
   - Run conditions → record metric
   - **Elasticity** = (Δmetric / Δparam) normalized
3. Identify **high-elasticity parameters** = most sensitive

**Output**: `attribution_<group>.csv` with:
- `param`: parameter name
- `metric`: target (e.g., 'mu_T16', 'mu_lowlight', 'NC_replete')
- `base`: baseline metric value
- `elasticity`: (hi − lo) / (0.2 × base) [unit-free]
- `abs_change`: (hi − lo) / 0.2 [absolute change per 10%]

---

## Technical Details

### Dilution Implementation

The core dilution mechanism in `acclimated_growth`:

```python
# Every simulated day:
for d in range(days):
    cstart = {g: y[L.sv[f'{g}/c']] for g in groups}  # Current carbon
    # ... run 24 hours of Euler integration ...
    for g in groups:
        c1 = y[L.sv[f'{g}/c']]                        # New carbon
        mu[g] = ln(c1 / cstart[g])                    # Growth this day
        # Dilute all constituents back to c_start
        y[idx[g]] *= c_start / max(c1, 1e-12)         # C, N, P, Chl, etc.
```

**Result**: Each group's internal ratios (N:C, P:C, Chl:C) remain self-consistent because all constituents scale together.

### Chemostat Dilution

For continuous cultures with inflow/outflow:

```python
dil = -D / 86400. * y                                  # Outflow: remove at rate D
dil[nut_idx] = D / 86400. * (nin[nut_idx] - y[nut_idx])  # Inflow minus outflow
y = y + (rates + dil) * dt
```

Where:
- `D` = dilution rate (day⁻¹), typically 0.1–0.3
- `nin` = inflow nutrient concentrations
- Washout time = 1/D (e.g., D=0.2 → 5 days mean residence time)

### Grazing Chamber Dilution

Prey held by **re-scaling after each timestep**:

```python
# In graze() loop:
for g in groups:
    idx = zvars(L, g)
    c = max(y[L.sv[f'{g}/c']], 1e-12)
    y[idx] *= max(prey_conc.get(g, 1e-6), 1e-6) / c  # Scale to target prey_conc
```

This assumes an external reservoir replenishes prey instantly—unrealistic, but isolates the predator response from prey dynamics.

---

### Integration Method

**Euler forward (1st order)**:
```
y_{n+1} = y_n + rates(y_n) * Δt
```

- Simple, stable for typical aquatic timescales
- Default Δt = 600 s (10 min) in most scripts
- Smaller Δt required for fast processes (e.g., Z4 ingestion with high prey)
- Clipped at 0: `y = np.maximum(y + r * dt, 0.)`

---

### FABM Parameter Structure

FABM parameters are accessed by **full hierarchical path**:

```python
L.par['P1/Um']           # P1 maximum photosynthetic rate
L.par['P1/Topt']         # P1 optimal temperature
L.par['N1/p']            # This would be a dependency or pool, not a parameter
```

For phytoplankton (DRAMA):

| Parameter | Meaning | Typical Range |
|-----------|---------|----------------|
| `Um` | Max photosynthetic rate (mg C mg Chl⁻¹ h⁻¹) | 2–8 |
| `alpha` | Photosynthetic efficiency (mg C mg Chl⁻¹ (µmol m⁻² s⁻¹)⁻¹) | 0.01–0.05 |
| `Topt` | Optimal temperature (°C) | 16–28 |
| `Dtho` | Half-saturation for temperature acclimation (°C) | 5–15 |
| `KtP`, `KtN` | Affinity for DIP, NO₃⁻ | 0.1–1 µmol/m³ |
| `KQP`, `KQN` | Quota half-sat (molP molC⁻¹, etc.) | 0.001–0.01 |
| `NCopt`, `PCopt` | Optimal quota (molN molC⁻¹) | 0.01–0.15 |
| `M`, `Dth` | Basal and temperature-dependent mortality (d⁻¹) | 0.001–0.1 |

See individual group parameter files in the DRAMA module for complete definitions.

---

## Examples by Group

### Phytoplankton (P1–P5)

**Files:**
- `mcy_experiments.py` → Microcystis (P3 non-toxic, P5 toxic)
- `diatoms_greens/dg_experiments.py` → Diatoms (P1) vs. Green algae (P2)
- `cryptophytes/crlab.py` → Cryptophytes (P4)

**Examples:**

#### Microcystis growth curves

```bash
cd virtual_lab
python mcy_experiments.py ../../setups/WE12/fabm_v27.yaml results curves
```

Outputs:
- `results/curves.csv`: Growth vs. T, light, pH, DIP, DIN
- `results/buoyancy.csv`: Sinking velocity vs. N quota (gas vacuole model)
- `results/parameters.json`: All P3, P5 parameters

#### Attribution: Which parameters matter for P5?

```bash
python mcy_experiments.py ../../setups/WE12/fabm_v27.yaml results attr=P5
```

Outputs:
- `results/attribution_P5.csv`: Elasticity of each parameter for mu, N:C, toxin, etc.
- Identifies top drivers of toxin production, cold-water growth, etc.

#### Diatom vs. Green competition

```bash
cd diatoms_greens
python dg_experiments.py ../../setups/WE12/fabm_v27_zph_kgl.yaml results comp
```

Outputs:
- `results/competition.csv`: Winner at different T, N:P ratios
- `results/comp_traj_T16_NP16.csv`, etc.: Trajectories showing dominance shifts

---

### Zooplankton (Z4, Z5)

**Files:**
- `zooplankton/zoo28.py` → Z4, Z5 functional response, selectivity
- `detritus/det_lab.py` → Detritus feeding (Z4 on R8, Z5 on R6)

**Examples:**

#### Z4 functional response

```python
from zoo_lab import build, acclimate_prey, graze
from lab import Lab

L = Lab(build('fabm_v27.yaml', 'zoo0d.yaml', zoo=('Z4',)))
yprey = acclimate_prey(L, T=20., conc=50., days=10)

# Single-prey experiments
for P_conc in [1, 5, 10, 25, 50, 100]:
    mu_z4, diag = graze(L, yprey, 
                        prey_conc={'P1': P_conc, 'P2': 0, 'P3': 0, 'P4': 0, 'P5': 0, 'B1': 1e-6},
                        zoo='Z4', days=5)
    print(f"P_conc={P_conc}: mu_Z4={mu_z4:.3f}, ingestion={diag.get('ingC_p1', 0):.3e}")
```

#### Z4 selectivity among phytoplankton

```python
# Mixed-prey experiment
mu_z4, diag = graze(L, yprey,
                    prey_conc={'P1': 10, 'P2': 10, 'P3': 10, 'P4': 10, 'P5': 10, 'B1': 1e-6},
                    zoo='Z4', days=5)
# Compare ingestion rates (IC_p1, IC_p2, etc.) to infer selectivity
```

---

### Mussels (Y3)

**Files:**
- `mussels/mussel_lab.py`, `mussel_experiments.py` → Clearance, respiration, mortality

**Example:**

```bash
cd mussels
python mussel_experiments.py path/to/base.yaml results
```

Outputs: Uptake vs. food quality, temperature effects on metabolism.

---

### Bacteria & Chemostat Tests

Older, archived scripts for testing specific modules (e.g., bacteria on DOC).

---

## Troubleshooting

### "Module 'pyfabm' not found"

**Solution:**
```bash
cd /path/to/pyfabm_repo
python setup.py install
# or use pip install -e .
```

Ensure FABM, ERSEM, DRAMA are built and linked:
```bash
python -c "import pyfabm; m = pyfabm.Model('test.yaml')" # Try a known yaml
```

---

### "KeyError: 'P1/c' in state variables"

**Cause:** `P1` not in base yaml or not carried through to 0-D yaml.

**Solution:**
```bash
# Check base yaml has P1
grep "P1:" fabm_v27.yaml

# Verify 0-D yaml includes it
python -c "import yaml; y = yaml.safe_load(open('phy0d.yaml')); print(list(y['instances'].keys()))"
```

---

### "acclimated_growth: values too close to 0, growth rate NaN"

**Cause:** Group is dying (biomass → 0) before acclimation.

**Solution:**
1. Check environment (temperature, light, nutrients) is reasonable
2. Increase initial concentration or starting conditions
3. Run longer before averaging (increase `days` or `avg_days`)
4. Inspect growth diagnostic: `L.diag('P1/mu')` during integration

---

### "Chemostat: one group dominates from start"

**Expected behavior** if that group has competitive advantage. Confirm by:
1. Checking if `D` (dilution rate) is too high → washes out slow growers
2. Running longer to allow transient → steady-state transition
3. Trying different initial concentrations or staggered inocula

---

### "PAR=0 (dark) produces non-zero growth"

**Cause:** Chemoautotrophy or basal respiration balance.

**Check:** Inspect parameter files; some groups (e.g., P4 mixotrophs) have heterotrophic uptake.

---

## Advanced: Custom Experiments

### Creating a New Experiment Script

Template:

```python
"""My custom virtual-lab experiment."""
import sys, os, numpy as np, pandas as pd
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)) + '/..')
from lab import Lab, acclimated_growth
from make0d import make0d

base_yaml = sys.argv[1]
out_dir = sys.argv[2]
os.makedirs(out_dir, exist_ok=True)

groups = ['P1', 'P2', 'P3', 'P4', 'P5']
make0d(base_yaml, groups, f'{out_dir}/phy0d.yaml')
L = Lab(f'{out_dir}/phy0d.yaml')

# Your experiment:
results = []
for my_var in [0.1, 0.5, 1.0, 5.0]:
    mu, diags = acclimated_growth(L, groups, PAR=my_var, days=15, avg_days=5)
    for g in groups:
        results.append({'var': my_var, 'group': g, 'growth': mu[g]})

df = pd.DataFrame(results)
df.to_csv(f'{out_dir}/results.csv', index=False)
print("Done!")
```

### Running from a Subdirectory

If your script is in `virtual_lab/my_experiment/my_script.py`:

```bash
cd my_experiment
PYTHONPATH=.. python my_script.py ../../../setups/WE12/fabm_v27.yaml results
```

This adds `virtual_lab/` to Python path so you can import `lab`, `make0d`, `zoo_lab`.

---

## References & Citations

1. **DRAMA module documentation**: See FABM/DRAMA module code for parameter definitions and equations.
2. **PyFABM**: https://github.com/fabm-model/pyfabm
3. **FABM**: Framework for Aquatic Biogeochemical Models (https://fabm.net)
4. **ERSEM**: European Regional Seas Ecosystem Model (Polimene et al., 2016)

---

## Notes for Contributors

- **Hard-coded paths**: Several scripts carry `/tmp/` or mounted paths from development. Update paths as needed in your environment.
- **Code quality**: Some scripts are verbatim copies from cloud sessions; refactoring is welcome.
- **New features**: To add a new module (e.g., new grazer), extend `lab.py` and `make0d.py` as needed; consider adding a `*_lab.py` helper similar to `zoo_lab.py`.

---

**Last updated:** 2026-12-09  
**Version**: v27–v28 (phaseIV)
