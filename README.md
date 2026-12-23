# Correcting Antarctic Ocean Carbon Estimates with PyTorch

> **Model credit and scope**
>
> A preliminary PyTorch side project testing whether neural networks can reduce bias in dissolved inorganic carbon estimates from ABS-Darwin, a 3-km MITgcm-Darwin ocean–ice–biogeochemistry model of the Amundsen and Bellingshausen Seas developed by the Nakayama Lab at Dartmouth College under Prof. Yoshihiro Nakayama. The results are exploratory and do not constitute an official model update.

**Can a 241-parameter neural network improve dissolved inorganic carbon estimates at Antarctic stations it has never seen?**

[![Notebook](https://img.shields.io/badge/Notebook-Run_the_lesson-1f6feb)](DIC_lab.ipynb)
[![Methods](https://img.shields.io/badge/Methods-ABS--Darwin-00796e)](docs/data.md)
![PyTorch](https://img.shields.io/badge/PyTorch-CPU-ee4c2c) ![MATLAB](https://img.shields.io/badge/MATLAB-R2026a-orange) ![Python](https://img.shields.io/badge/Python-3.12-blue) [![License](https://img.shields.io/badge/code-MIT-green)](LICENSE)

![DIC estimates before and after correction with signed errors by depth](figures/evaluation.png)
<sub>Each dot represents one of 272 held-out bottles. Points above the dashed line indicate overestimation. The right panel shows where the correction helped and where it made errors worse.</sub>

## The problem in one minute

A ship collects water at a particular location, depth and time. ABS-Darwin estimates carbon concentrations throughout the ocean, including places no ship visited. When the two disagree, how much of that difference can we predict from the model and the geography alone?

Take one test bottle. The simulation estimated **2,197.04 mmol/m³**. The neural network subtracted **1.69**, bringing the estimate closer to the measured **2,183.43**. That small adjustment helped, but most of the error remained. The test below asks how often corrections like this improve the overall result.

## Key results

**PyTorch reduced test RMSE by 32.46%** relative to the original simulation. Linear regression achieved slightly lower RMSE. The main lesson is how to evaluate a neural network against simpler alternatives.

All methods were evaluated on the same 272 held-out bottles at 19 stations in 18 model columns. All errors are in mmol/m³. Bias is prediction minus observation. Pearson r is dimensionless.

| Method | RMSE | MAE | Bias | r | Station-balanced RMSE |
|---|---:|---:|---:|---:|---:|
| Original | 21.10 | 16.04 | +10.81 | 0.9374 | 20.52 |
| Mean training offset | 18.13 | 13.31 | −0.44 | 0.9374 | 17.92 |
| Linear regression | **14.18** | 8.13 | +0.22 | 0.9589 | **15.36** |
| PyTorch MLP | 14.25 | **8.09** | −0.22 | 0.9592 | 15.68 |

[Full precision](results/metrics.csv) · [Split counts](results/counts.csv) · [Learning history](results/learning.csv)

**Interpretation.** The network reduced the deep positive bias, but increased underestimation in the 100–300 m band. A single split cannot establish whether differences of a few hundredths between the two fitted models will persist. A high correlation can coexist with a large offset.

## Read this if you work in…

| Field | Where to start |
|---|---|
| **Machine learning** | Follow one [forward pass and training loop](docs/lecture.md) and compare the network with three baselines. |
| **Oceanography** | Inspect the [matching and unit conversions](docs/data.md) used to compare profiles with bottle samples. |
| **Scientific computing** | Follow the path from [MATLAB diagnostics](prepare_dic.m) to [CPU training](lesson.py) and [independent verification](verify_dic.m). |
| **Model evaluation** | Inspect the [station split](results/counts.csv) and compare bottle-weighted and station-balanced errors. |

## How it works

MATLAB matched 1,368 bottles to model estimates in the Amundsen and Bellingshausen Seas. The learning experiment uses 1,357 GLODAPv3 matches at 92 stations. The other 11 matches had assumed units. Grouping by grid column keeps neighbouring depths from a single profile together.

```mermaid
flowchart TD
    A[ABS-Darwin summer profiles] --> C[Match location and depth in MATLAB]
    B[Shipboard DIC measurements] --> C
    C --> D[Group 92 stations into 88 model columns]
    D --> E[Train • 59 stations]
    D --> F[Validate • 14 stations]
    D --> G[Test • 19 stations]
    E --> H[Fit scalers and learn corrections]
    H --> I[Restore best validation epoch]
    F --> I
    I --> J[Compare all four methods]
    G --> J
    J --> K[Verify 20 statistics in MATLAB]
```

The network takes simulated DIC, sample depth, latitude, longitude and local seafloor depth. Its training target is observed DIC minus simulated DIC. The corrected value is the original estimate plus the predicted difference. No neural network runs inside MITgcm.

## Selected figures

| Where were the samples collected? | When did training stop helping? |
|---|---|
| [![Station split and training profiles](figures/sampling.png)](figures/sampling.png) | [![Training and validation losses](figures/training.png)](figures/training.png) |
| **How much error remains?** | **Which estimates run high?** |
| [![RMSE by method](figures/errors.png)](figures/errors.png) | [![Bias by method](figures/bias.png)](figures/bias.png) |

The network restored epoch 137 after 80 further epochs without improvement. Click a figure to inspect it at full size.

## Quick start

**[Open the worked notebook](DIC_lab.ipynb)** to follow the experiment without installing anything. [Class notes](docs/lecture.md) explain tensors, residuals, backpropagation and evaluation.

Use Python 3.12. In a terminal at the project root on macOS or Linux, run

```bash
git clone https://github.com/AshfaqAhmed-40/antarctic-ocean-carbon-pytorch.git
cd antarctic-ocean-carbon-pytorch
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python lesson.py
```

To work cell by cell, install JupyterLab with `python -m pip install jupyterlab`, then run `python -m jupyter lab DIC_lab.ipynb`. Choose the project environment as your kernel. The demo generates 90 imaginary profiles with a fixed seed and writes to `private/demo/`. On a headless machine set `MPLBACKEND=Agg`. The five direct dependencies are pinned to the versions used for the field run on an Apple Silicon CPU. Other platforms may need a compatible PyTorch wheel.

![Example output on synthetic data](figures/synthetic.png)
<sub>Synthetic teaching example. These numbers differ from the field results above.</sub>

## Repository layout

```text
├── DIC_lab.ipynb      Worked example with synthetic profiles
├── lesson.py          Python experiment with demo and field modes
├── prepare_dic.m      Match ocean model output to observations
├── verify_dic.m       Check Python metrics independently
├── docs/              Lecture notes and data guide
├── figures/           Evaluation, sampling and learning curves
└── results/           Aggregate field metrics, counts and loss history
```

## Reproducibility

The demo runs from generated profiles. The field experiment requires the original model archive and observations described in the [data guide](docs/data.md). MATLAB reproduced all 20 evaluation statistics to within 10⁻⁷. Repeating the CPU training run returned the same test scores.

The experiment tests interpolation among sampled stations. Nearby locations and cruises can occur on both sides of the split. The model period and sampling dates differ, and no carbon trend was removed. These results cannot establish changes in ocean carbon uptake, performance in winter or accuracy at future dates.

Ten accepted model windows had February or March midpoints in 1992–1996. Observations include January and extend through 2017. The residual can reflect sampling differences as well as model error.

## Citation

> Ahmed, A. *Correcting Antarctic Ocean Carbon Estimates with PyTorch*. [Educational software and notebook](https://github.com/AshfaqAhmed-40/antarctic-ocean-carbon-pytorch).

## Acknowledgments and licenses

The Nakayama Lab at Dartmouth College, led by Prof. Yoshihiro Nakayama, developed the regional ABS-Darwin model and simulations. GLODAPv3 supplied the observations used for training. See the [source notes](docs/data.md) for attribution and exclusions.

Code is available under the [MIT License](LICENSE). Source datasets remain subject to their own terms. The tutorial was developed with AI assistance.

**Ashfaq Ahmed, Ph.D.** · Postdoctoral researcher, Dartmouth College · [Website](https://ahmedashfaq.com/) · [LinkedIn](https://www.linkedin.com/in/ashfaqahmed40) · [ORCID](https://orcid.org/0009-0003-0561-0916)
