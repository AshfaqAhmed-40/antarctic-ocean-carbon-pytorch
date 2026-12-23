# A first PyTorch class in eight steps

Allow 45–60 minutes. Keep DIC_lab.ipynb open beside these notes. The public notebook uses synthetic data. The numbers in this lesson refer to the local field experiment. Start by writing down one hypothesis about where DIC error increases with depth. Check it at the end.

## 1 · Why predict a correction?

Dissolved inorganic carbon is the sum of dissolved CO₂ including carbonic acid, bicarbonate and carbonate in seawater. Imagine taking one bottle at 100 m. The bottle gives a concentration for a particular place and moment. The ocean model supplies a concentration for a grid cell and averaging window. Their difference includes mismatches in space and time as well as measurement and model errors.

Write the problem on paper. If the simulation gives 2,200 and a bottle gives 2,180, the physical model has a positive error of 20. Our supervised learning target is −20. To recover a predicted concentration we add the learned residual to the simulated concentration. The uncorrected simulation is a useful starting estimate.

**Checkpoint.** Would passing MATLAB's bias column as a predictor help? It would leak the answer. The bias contains the observed value, which would be unavailable at a new station.

## 2 · Understand the split

The field table has 1,357 rows after filtering. They are clustered into 92 station labels and 88 grid columns. Sampling 272 bottles at random could let the network memorize a location and appear to perform well there.

| Purpose | Grid columns | Station labels | Bottles |
|---|---:|---:|---:|
| Learn the weights | 56 | 59 | 894 |
| Choose when to stop | 14 | 14 | 191 |
| Evaluate once | 18 | 19 | 272 |

GroupShuffleSplit uses seed 42 to reserve test columns and seed 43 to select validation columns among the rest. The assertions check actual station and column separation. Each test row still belongs to the same broad study area. Nearby stations can be highly correlated. The experiment says little about performance on an entirely new cruise.

## 3 · Think in tensors

A tensor is a multidimensional array. One training example has five features in a fixed order. Stacking examples gives an 894 × 5 matrix. Each training target is a single number, so the target matrix has shape 894 × 1. The first dimension always indexes bottles here.

Scale each column as z = (value − training mean) / training standard deviation. If a depth is 1,500 m, its training mean is 1,000 m and the standard deviation is 500 m, its standardized value is 1. Fit these constants using training data only. Standardized values have no units. Convert outputs back to mmol/m³ before adding the correction.

**Try it.** Print X[train[:3]] and y[train[:3]]. Then print their shapes. When a shape surprises you, pause before computing a loss.

## 4 · Follow one forward pass

```mermaid
flowchart LR
    A["5 standardized features"] --> B["16 weighted sums + ReLU"]
    B --> C["8 weighted sums + ReLU"]
    C --> D["1 signed output"]
    D --> E["Undo target scaling"]
    E --> F["Add to simulated DIC"]
```

A neuron calculates a weighted sum plus an intercept. For two example inputs 2 and −1, weights 0.5 and 2, and bias 0.25, the result is −0.75. ReLU returns max(0, value), so this neuron emits zero. Other neurons can stay active. The final layer is unrestricted.

| Layer | Batch output | Parameters |
|---|---|---:|
| Input | 894 × 5 | 0 |
| Linear 5 to 16 | 894 × 16 | 80 weights + 16 biases |
| ReLU | 894 × 16 | 0 |
| Linear 16 to 8 | 894 × 8 | 128 weights + 8 biases |
| ReLU | 894 × 8 | 0 |
| Linear 8 to 1 | 894 × 1 | 8 weights + 1 bias |

That gives 241 trainable parameters. The number of independent locations is much smaller, so comparing against simple alternatives is essential.

## 5 · Read the training loop aloud

| Statement | Meaning |
|---|---|
| net.train() | Select training behavior. This matters especially for layers such as dropout. |
| optimizer.zero_grad() | Clear the accumulated derivatives from the last step. |
| net(X[train]) | Predict one standardized correction per training row. |
| loss_fn(...) | Average the squared distance between predicted and target corrections. |
| loss.backward() | Use automatic differentiation to find the derivative of the loss with respect to every learned weight and bias. |
| optimizer.step() | Let Adam update the parameters using the gradient history. The starting learning rate is 0.001. |
| net.eval() | Select evaluation behavior. This call alone does not disable gradients. |
| torch.no_grad() | Skip recording gradient computations during evaluation. |

A simple hand calculation explains the gradient. Suppose a single output is w times 2 and the target is 6. At w = 1 the prediction is 2, loss is 16 and derivative is 2 × (2 − 6) × 2 = −16. A plain gradient descent step of size 0.01 increases w to 1.16. Adam uses a different update rule, but uses the same derivative.

![Training and validation MSE](../figures/training.png)

The training curve falls after the validation curve flattens. The lowest validation loss occurred at epoch 137. Patience of 80 led to stopping at 217 and restoring the saved weights from 137. Validation error can be smaller than training error because the validation stations may be easier. Do not choose an epoch using test performance.

## 6 · Compare with simpler explanations

A constant training offset moves every estimate by the same amount. It barely costs anything and leaves correlation unchanged. Linear regression allows a different correction depending on location, depth and modeled DIC. The neural network can also learn bends and interactions.

| Metric | How to calculate it | Interpretation |
|---|---|---|
| Bias | Mean prediction minus observation | Direction of systematic error |
| MAE | Mean absolute error | Typical magnitude without cancellation |
| RMSE | Square root of mean squared error | Larger misses matter more |
| Pearson r | Correlation between predictions and observations | Linear association, insensitive to a constant shift |
| Station-balanced RMSE | Average squared error within each station, average those means, then take the square root | Prevents profiles with more bottles from dominating |

The raw test RMSE was 21.1002. PyTorch gave 14.2517. Compute 100 × (1 − 14.2517 / 21.1002) = 32.46%. Linear regression gave 14.1788. PyTorch's MAE was slightly smaller. Neither the metrics nor this single split establish a reliable advantage over linear regression.

## 7 · Explain a failure

One test bottle measured 2,183.43 mmol/m³. The model predicted 2,197.04. The network proposed −1.69, giving 2,195.35. Absolute error fell from 13.61 to 11.92. This is a partial improvement. In contrast, the 100–300 m bin shows a larger negative mean error after correction. Examine both improvements and failures.

**Exercise.** In the local test_predictions.csv, compute abs(PyTorch − obs) minus abs(Original − obs). Positive values are worse. Group by depth or cruise. A small group may be dominated by a few samples.

## 8 · Practice for a technical interview

**What was your scientific question?** Could simulation output and four geographic or depth variables predict a useful correction for DIC at held-out stations?

**Why use PyTorch?** It made the forward pass, gradients and parameter updates explicit. A 241-parameter network was enough to practice the complete workflow on a CPU.

**Why keep the linear model?** It achieved slightly better test RMSE, is easier to inspect and demonstrated how much improvement the simple relationship already captured.

**What would you change next?** Hold out cruises, match the sampling season more closely and test a depth-only baseline. Use a fresh evaluation plan for new model choices. If selecting among many variants, reserve a new untouched test set.

**When can I claim the skill?** Rebuild the network without copying, explain why the correction sign matters, recover the best checkpoint and interpret one worse prediction. Describe this as a small assisted PyTorch project and be clear about what you implemented or modified yourself.
