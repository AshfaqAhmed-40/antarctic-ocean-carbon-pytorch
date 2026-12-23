# Learning a carbon correction with PyTorch
**Ashfaq Ahmed · Amundsen and Bellingshausen Seas · A beginner lab in scientific machine learning**

Can a tiny neural network improve an ocean model's estimate of dissolved inorganic carbon (DIC) at a station it has never seen?

On one split of Antarctic observations, the network cut root mean squared error by **32.46%** compared with the uncorrected simulation. A linear correction performed about as well, with a slightly lower RMSE. That comparison is the most interesting result of the experiment.

![Observed versus predicted DIC with mean error by depth](figures/evaluation.png)

## Start here

1. Open [the annotated notebook](DIC_lab.ipynb) for a runnable lesson with synthetic data. The code cells already include example output. The synthetic scores differ from the field results below.
2. Read [the class notes](docs/lecture.md) to learn how to interpret the results, follow a prediction by hand and practice explaining the experiment.
3. See [the data and MATLAB guide](docs/data.md) for field-data requirements, source attribution, assumptions and checks.

### Run on a CPU

Use Python 3.12. In a terminal at the project root on macOS or Linux, run

```bash
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python lesson.py
```

To work cell by cell, install JupyterLab with `python -m pip install jupyterlab`, then run `python -m jupyter lab DIC_lab.ipynb`. Choose the project environment as your kernel. The demo generates 90 imaginary profiles with a fixed seed and writes to `private/demo/`. On a headless machine set `MPLBACKEND=Agg`. The five direct dependencies are pinned to the versions used for the field run on an Apple Silicon CPU. Other platforms may need a compatible PyTorch wheel.

## Experiment design

```mermaid
flowchart TD
    A[ABS-Darwin DIC profiles] --> C[MATLAB spatial and vertical match]
    B[Shipboard DIC observations] --> C
    C --> D[Keep GLODAPv3 with verified units]
    D --> E[Group by model grid column]
    E --> F[Training · 59 stations]
    E --> G[Validation · 14 stations]
    E --> H[Test · 19 stations]
    F --> I[Fit scalers and correction models]
    G --> J[Select neural network epoch]
    I --> J
    J --> K[Freeze weights and predict]
    H --> K
    K --> L[Compare four methods on the same bottles]
    L --> M[Recalculate statistics in MATLAB]
```

The network takes simulated DIC, sample depth, latitude, longitude and local seafloor depth. Its training target is observed DIC minus simulated DIC. The corrected value is the original estimate plus the predicted difference. No neural network runs inside MITgcm.

## Field results

All methods were evaluated on the same 272 held-out bottles at 19 stations in 18 model columns. All errors are in mmol/m³. Bias is prediction minus observation. Pearson r is dimensionless.

| Method | RMSE | MAE | Bias | r | Station-balanced RMSE |
|---|---:|---:|---:|---:|---:|
| Original | 21.10 | 16.04 | +10.81 | 0.9374 | 20.52 |
| Mean training offset | 18.13 | 13.31 | −0.44 | 0.9374 | 17.92 |
| Linear regression | **14.18** | 8.13 | +0.22 | 0.9589 | **15.36** |
| PyTorch MLP | 14.25 | **8.09** | −0.22 | 0.9592 | 15.68 |

[Full precision](results/metrics.csv) · [Split counts](results/counts.csv) · [Learning history](results/learning.csv)

**Interpretation.** The network reduced the deep positive bias, but increased underestimation in the 100–300 m band. A single split cannot establish whether differences of a few hundredths between the two fitted models will persist. A high correlation can coexist with a large offset.

![Station allocation and training profiles](figures/sampling.png)

The experiment tests interpolation among sampled stations. Nearby locations and cruises can occur on both sides of the split. The model period and sampling dates differ, and no carbon trend was removed. These results cannot establish changes in ocean carbon uptake, performance in winter or accuracy at future dates.

## Files and credit

- [lesson.py](lesson.py) implements both modes in eight teaching sections. [prepare_dic.m](prepare_dic.m) adapts the original ABS-Darwin validation workflow. [verify_dic.m](verify_dic.m) independently recomputes the test statistics.
- The model and simulations come from the Nakayama Lab at Dartmouth College, led by Prof. Yoshihiro Nakayama. The underlying observations belong to their source projects. The MIT license covers code only.
- This educational project was prepared with AI assistance. The public example uses generated profiles. Raw observations, the model archive, individual matched records, weights and local notebooks are excluded. Review permissions for derived figures and statistics before publication.
