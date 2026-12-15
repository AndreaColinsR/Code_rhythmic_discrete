function [Nbetter,pass90]=bootstrap(CCA_modelA,CCA_modelB)

%% we test if each element of CCA_modelA is higher than all elements of CCA_modelB

%% make sure there are no nans

CCA_modelA=CCA_modelA(~isnan(CCA_modelA));
CCA_modelB=CCA_modelB(~isnan(CCA_modelB));

NA=numel(CCA_modelA);
NB=numel(CCA_modelB);
is_better=nan(size(NA)); %% each element of this array tells how many times 
% model A performs better than element i of CCA_modelB.

for i=1:NA
    is_better(i)= nnz(CCA_modelA(i)>CCA_modelB(:));
end

Nbetter = sum(is_better)/(NA*NB);

pass90=Nbetter>=0.90;

end