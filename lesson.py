# %% [markdown]
# # Can five numbers improve an Antarctic carbon estimate?
# **Ashfaq Ahmed · ABS-Darwin · Beginner PyTorch lab**
#
# Start with a physical model and one bottle of seawater. At the bottle's location and depth the model says 2,200 and the instrument says 2,180 mmol/m³. The model error is +20. What should we add to the model? **−20**. That sign is the most important line in this experiment.
#
# The network will see five numbers. It will never see the bottle measurement as an input. Work through the cells in order. Before each output, predict what you expect to see.
# %%
from pathlib import Path
import os
import copy
import numpy as np
import pandas as pd
import torch
from torch import nn
from sklearn.model_selection import GroupShuffleSplit
from sklearn.linear_model import LinearRegression
from sklearn.preprocessing import StandardScaler
import matplotlib.pyplot as plt

torch.set_num_threads(1)
torch.manual_seed(42)
torch.use_deterministic_algorithms(True)
plt.rcParams.update({'figure.dpi':110, 'axes.spines.top':False,
                     'axes.spines.right':False, 'axes.titlelocation':'left'})
teal, navy, coral, gold = '#00796e','#173650','#c84b31','#ad7400'
mode = os.getenv('DIC_MODE','demo')
assert mode in ('demo','real')
out = Path('private') / mode
out.mkdir(exist_ok=True, parents=True)
def finish(fig, name):
    fig.savefig(out / (name+'.png'), dpi=175, bbox_inches='tight', facecolor='white')
    if plt.get_backend().lower() != 'agg': plt.show()
    plt.close(fig)
print('Dataset:', mode, '| PyTorch:', torch.__version__)
# %% [markdown]
# ## 1. Read the rows
# Demo mode generates imaginary profiles to make the whole lesson runnable without research files. Real mode reads the table created by MATLAB. Each row is one matched depth. Model DIC and observed DIC must use the same units. The real run uses only GLODAPv3 because the ASPIRE DIC units in this export are flagged as assumed.
# %%
def toy_profiles():
    rng = np.random.default_rng(24)
    rows = []
    for station in range(90):
        lon, lat = rng.uniform(-126,-73), rng.uniform(-75,-65)
        bottom = rng.uniform(400,4000)
        offset = rng.normal(0,6)
        for z in np.geomspace(5, bottom*0.9, 15):
            model = 2290 - 110*np.exp(-z/250) + rng.normal(0,7)
            obs = model - 25*np.exp(-z/400) + offset + rng.normal(0,5)
            rows.append([station,station,0,model,z,lat,lon,bottom,obs])
    return pd.DataFrame(rows,columns='station i j mod depth lat lon colH obs'.split())

features = ['mod','depth','lat','lon','colH']
if mode == 'real':
    raw = pd.read_csv('private/matched.csv')
    assert (raw['var']=='DIC').all()
    assert np.allclose(raw['bias'],raw['mod']-raw.obs)
    df = raw.loc[(raw.source=='GLODAPv3') & (raw.unit_status=='verified')].copy()
else:
    df = toy_profiles()
df = df.reset_index(drop=True)
assert np.isfinite(df[features+['obs','i','j']]).all().all()
assert df.station.notna().all() and (df.depth <= df.colH).all()
df['target'] = df.obs - df['mod']
print(df[features+['obs','target']].describe().round(2))
# %% [markdown]
# ## 2. Give each site just one job
# Two bottles from one profile share geography, bottom depth and much of their water history. A random row split lets a network see a nearby bottle before its exam. Instead keep every model column together, even if two stations map to that column. Check that no station crosses partitions. A group split does not guarantee geographic isolation or unseen cruises.
#
# Reserve 20% of columns for the final test. Of the remaining 80%, set aside 20% for validation. That leaves about 64% for fitting. These are column fractions, so the row counts will differ.
# %%
groups = df.groupby(['i','j']).ngroup()
def split(rows, seed):
    splitter = GroupShuffleSplit(n_splits=1, test_size=0.20, random_state=seed)
    a,b = next(splitter.split(rows,groups=groups.iloc[rows]))
    return rows[a], rows[b]

pool,test = split(np.arange(len(df)),42)
train,val = split(pool,43)
parts = {'Train':train,'Validation':val,'Test':test}
df['split'] = ''
for name, idx in parts.items():
    df.loc[idx,'split'] = name
assert (df.split!='').all()
assert df.groupby('station').split.nunique().max()==1
assert df.groupby(['i','j']).split.nunique().max()==1
counts = df.groupby('split').agg(rows=('mod','size'), stations=('station','nunique'))
counts['columns'] = groups.groupby(df.split).nunique()
print(counts)
counts.to_csv(out/'counts.csv')
# %% [markdown]
# ### Look at sampling before fitting
# Each dot on the left is a sampled location. Points can overlap. The right panel uses training data only. Depth increases downward. Ask whether the vertical gradient alone could explain a high correlation.
# %%
fig,ax = plt.subplots(1,2,figsize=(10,4),layout='constrained')
for (name,idx),color in zip(parts.items(),[teal,gold,coral]):
    sites = df.iloc[idx].drop_duplicates('station')
    ax[0].scatter(sites.lon,sites.lat,s=22,color=color,label=name)
ax[0].set(xlabel='Longitude (°E)',ylabel='Latitude (°N)',title='A   Sampling locations')
ax[0].legend(frameon=False,fontsize=8)
for key,col,label in [('mod',navy,'Model'),('obs',coral,'Observed')]:
    ax[1].scatter(df.loc[train,key],df.loc[train,'depth'],s=5,alpha=.45,c=col,label=label)
ax[1].invert_yaxis()
ax[1].set(xlabel='DIC (mmol/m³)',ylabel='Depth (m)',title='B   Training profiles')
ax[1].legend(frameon=False)
finish(fig,'sampling')
# %% [markdown]
# ## 3. Convert numbers into tensors
# Bottom depth can reach thousands of metres while latitude varies by a few degrees. For each feature subtract its training mean and divide by its training standard deviation. Apply those same constants everywhere. We also standardize the target and undo that step before interpreting the output.
#
# A tensor here is a rectangular array. X has five columns and y has one. Keeping y two-dimensional avoids subtracting an N-vector from an N-by-1 matrix and accidentally creating an N-by-N loss.
# %%
sx = StandardScaler().fit(df.loc[train,features])
sy = StandardScaler().fit(df.loc[train,['target']])
X = torch.tensor(sx.transform(df[features]),dtype=torch.float32)
y = torch.tensor(sy.transform(df[['target']]),dtype=torch.float32)
print('X:',X.shape,' y:',y.shape)
print('First training row after scaling:', X[train[0]])
# %% [markdown]
# ## 4. Build the network
# A linear layer forms weighted sums and adds an intercept. ReLU replaces negative hidden values with zero. Without nonlinearities, the three linear layers would collapse to a single affine function. The final layer has no ReLU because corrections can have either sign.
#
# Count weights and biases: (5×16 + 16) + (16×8 + 8) + (8×1 + 1) = 241. The final number is a standardized correction, not a concentration.
# %%
net = nn.Sequential(nn.Linear(5,16),nn.ReLU(),nn.Linear(16,8),
                    nn.ReLU(),nn.Linear(8,1))
assert sum(p.numel() for p in net.parameters()) == 241
assert net(X[train]).shape == y[train].shape
loss_fn = nn.MSELoss()
optimizer = torch.optim.Adam(net.parameters(),lr=0.001)
print(net)
# %% [markdown]
# ## 5. Train and choose an epoch
# One epoch uses all training rows in one batch. Clear old gradients, predict, measure mean squared error, differentiate, then take one Adam step. Validation receives no gradient updates. Keep a deep copy when validation improves so later updates cannot overwrite the best weights. Stop after 80 epochs without improvement or 1,000 epochs.
# %%
history = []
best_loss = float('inf')
for epoch in range(1,1001):
    net.train()
    optimizer.zero_grad()
    loss = loss_fn(net(X[train]),y[train])
    loss.backward()
    optimizer.step()
    net.eval()
    with torch.no_grad():
        train_loss = loss_fn(net(X[train]),y[train]).item()
        val_loss = loss_fn(net(X[val]),y[val]).item()
    history.append([epoch,train_loss,val_loss])
    if val_loss < best_loss:
        best_loss = val_loss
        best_epoch = epoch
        best_weights = copy.deepcopy(net.state_dict())
    if epoch-best_epoch >= 80:
        break
net.load_state_dict(best_weights)
curve = pd.DataFrame(history, columns=['epoch','train','validation'])
curve.to_csv(out/'learning.csv',index=False)
fig,ax = plt.subplots(figsize=(8,3.3),layout='constrained')
ax.plot(curve.epoch,curve.train,label='Train',color=teal)
ax.plot(curve.epoch,curve.validation,label='Validation',color=coral)
ax.axvline(best_epoch,color=navy,ls=':',label=f'Restored epoch {best_epoch}')
ax.set(xlabel='Epoch',ylabel='Standardized MSE',title='Choose weights on validation data')
ax.legend(frameon=False)
finish(fig,'training')
# %% [markdown]
# ## 6. Open the test set
# Test against three alternatives. Leaving the model alone costs nothing. Adding the mean training residual fixes one global offset. Linear regression uses all five inputs. Only the neural network learns a nonlinear adjustment. All four methods face the same bottles.
# %%
base = df.loc[test,'mod'].to_numpy()
truth = df.loc[test,'obs'].to_numpy()
linear = LinearRegression().fit(X[train].numpy(),df.loc[train,'target'])
net.eval()
with torch.no_grad():
    delta = sy.inverse_transform(net(X[test]).numpy()).ravel()
pred = {'Original':base,'Mean offset':base+df.loc[train,'target'].mean(),
        'Linear':base+linear.predict(X[test].numpy()),'PyTorch':base+delta}
assert all(p.shape==truth.shape and np.isfinite(p).all() for p in pred.values())
def score(p):
    e = p-truth
    station_mse = pd.Series(e**2,index=test).groupby(df.station).mean()
    return [np.sqrt(np.mean(e**2)),np.mean(abs(e)),e.mean(),
            np.corrcoef(p,truth)[0,1],np.sqrt(station_mse.mean())]
metrics = pd.DataFrame({k:score(p) for k,p in pred.items()},
    index=['RMSE','MAE','bias','r','station_balanced_RMSE']).T
print(metrics.round(4).to_string())
metrics.to_csv(out/'metrics.csv')
result = df.loc[test].copy()
for name,p in pred.items():
    result[name]=p
result.to_csv(out/'test_predictions.csv',index=False)
torch.save({'weights':best_weights,'features':features,'mean':sx.mean_.tolist(),
    'scale':sx.scale_.tolist(),'target_mean':sy.mean_.item(),
    'target_scale':sy.scale_.item(),'epoch':best_epoch},out/'network.pt')
# %% [markdown]
# ## 7. Where does the correction help?
# Each point below compares the prediction with a bottle. A point above the diagonal is an overestimate. The same limits make the panels comparable. In the third panel a point on the vertical line has zero mean signed error. Opposite errors may cancel even when RMSE is large.
# %%
fig,ax = plt.subplots(1,3,figsize=(12,4),layout='constrained')
limits = [min(truth.min(),base.min(),pred['PyTorch'].min())-5,
          max(truth.max(),base.max(),pred['PyTorch'].max())+5]
for a,k,c in zip(ax,['Original','PyTorch'],[navy,teal]):
    a.plot(limits,limits,ls='--',lw=1,c='gray')
    a.scatter(truth,pred[k],alpha=.45,c=c,s=12)
    a.set(xlim=limits,ylim=limits,xlabel='Observed DIC (mmol/m³)',
          title=f"{k}   RMSE {metrics.loc[k,'RMSE']:.2f}")
    a.set_aspect('equal')
ax[0].set_ylabel('Predicted DIC (mmol/m³)')
edges = [0,100,300,700,1500,6000]
bands = pd.cut(result.depth,edges,right=False)
ax[2].axvline(0,color='gray',ls='--')
for k,c in [('Original',navy),('PyTorch',teal)]:
    b = (result[k]-result.obs).groupby(bands,observed=False).mean()
    ax[2].plot(b,np.arange(len(b)),'o-',label=k,c=c)
ax[2].set_yticks(range(len(b)),[f'{a}–{z} m' for a,z in zip(edges,edges[1:])])
ax[2].invert_yaxis()
ax[2].set(title='Bias by depth',xlabel='Prediction − observation (mmol/m³)')
ax[2].legend(frameon=False,fontsize=8)
finish(fig,'evaluation')
print('Lowest test RMSE:',metrics.RMSE.idxmin())
# %% [markdown]
# ## 8. Explain one prediction
# The last line shows the actual held-out result, including the sign of the learned correction. Cover the observed value and ask which numbers would be available without collecting a bottle. The network cannot identify the physical cause of the difference.
# %%
print(f'Model {base[0]:.2f} + correction ({delta[0]:+.2f}) = {pred["PyTorch"][0]:.2f} mmol/m³')
print(f'Observed {truth[0]:.2f} mmol/m³')
