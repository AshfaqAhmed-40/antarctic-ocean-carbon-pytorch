% Independent MATLAB audit of the held-out predictions, in mmol per cubic metre.
folder=fullfile('private','real');
T=readtable(fullfile(folder,'test_predictions.csv'),'VariableNamingRule','preserve');
R=readtable(fullfile(folder,'metrics.csv'),'VariableNamingRule','preserve');
names=["Original","Mean offset","Linear","PyTorch"];
assert(all(string(R{:,1})==names'))
assert(all(abs(T.Original-T.mod)<1e-8))
assert(all(abs(T.target+T.bias)<1e-8))
g=findgroups(string(T.station));
for k=1:4
    p=T.(names(k));
    e=p-T.obs;
    cc=corrcoef(p,T.obs);
    score=[sqrt(mean(e.^2)),mean(abs(e)),mean(e),cc(1,2),sqrt(mean(splitapply(@mean,e.^2,g)))];
    assert(max(abs(score-R{k,2:6}))<1e-7)
    fprintf('%s: RMSE %.4f MAE %.4f bias %+.4f r %.4f station-balanced RMSE %.4f\n',names(k),score)
end
fprintf('PASS: all 20 test statistics agree.\n')
