function summary = run_metal_constraints(modelFile, coefficientFile, mediumFile, outDir, metalRatio)
% Single-model example, adapted from the existing second-cohort pipeline.
% Add COBRA, RAVEN and the licensed Gurobi MATLAB interface to your path first.
% WT pFBA -> four independent caps, each relative to the SAME WT solution.
codeDir=fileparts(mfilename('fullpath')); project=fileparts(codeDir);
if nargin<1, modelFile=fullfile(project,'ecmodels','A549__GSM7701357.mat'); end
if nargin<2, coefficientFile=fullfile(project,'coefficients','A549__GSM7701357.csv'); end
if nargin<3, mediumFile=fullfile(codeDir,'medium.csv'); end
if nargin<4, outDir=fullfile(fileparts(project),'generated','metal_constraints'); end
if nargin<5, metalRatio=0.20; end
assert(isscalar(metalRatio) && isfinite(metalRatio) && metalRatio>0 && metalRatio<=1, ...
    'metalRatio must be in (0,1].');
for name={'gurobi','findExcRxns','findRxnsFromMets','changeRxnBounds','addReaction','addMetabolite'}
    assert(~isempty(which(name{1})),'Missing dependency: %s',name{1});
end
[~,modelName,extension]=fileparts(modelFile);
if strcmpi(extension,'.mat')
    saved=load(modelFile,'ecModel');
    assert(isfield(saved,'ecModel'),'MAT input requires an ecModel variable.');
    model=saved.ecModel;
    % RAVEN exports unqualified protein pseudo-metabolite identifiers to YAML.
    % Use that same export/import convention for the published MAT snapshots.
    assert(~isempty(which('writeYAMLmodel')) && ~isempty(which('readYAMLmodel')), ...
        'RAVEN writeYAMLmodel/readYAMLmodel required for MAT inputs.');
    temporary=[tempname '.yml']; cleanup=onCleanup(@() delete(temporary)); %#ok<NASGU>
    writeYAMLmodel(model,temporary); model=readYAMLmodel(temporary);
else
    assert(any(strcmpi(extension,{'.yml','.yaml'})),'Input must be .mat or .yml/.yaml.');
    model=readYAMLmodel(modelFile);
end
assert(~any(startsWith(string(model.rxns),'cofactor_')), ...
    'Start from a baseline ecModel without a pre-existing metal layer.');
pool=find(strcmp(model.rxns,'prot_pool_exchange'));
bio=find(strcmp(model.rxns,'MAR13082'));
assert(isscalar(pool) && isscalar(bio),'Human-GEM biomass/protein-pool reactions missing.');
medium=readtable(mediumFile,'TextType','string');
assert(all(ismember({'metabolite','lower_bound'},medium.Properties.VariableNames)), ...
    'Medium CSV requires metabolite,lower_bound.');
assert(all(isfinite(medium.lower_bound) & medium.lower_bound<=0),'Invalid uptake lower bounds.');
assert(numel(unique(medium.metabolite))==height(medium),'Duplicate medium metabolites.');
exchange=model.rxns(findExcRxns(model));
model=changeRxnBounds(model,exchange,0,'l');
for i=1:height(medium)
    hit=intersect(exchange,findRxnsFromMets(model,cellstr(medium.metabolite(i))),'stable');
    assert(isscalar(hit),'Medium metabolite must map to exactly one exchange: %s',medium.metabolite(i));
    model=changeRxnBounds(model,hit,medium.lower_bound(i),'l');
end
model.lb(pool)=-148.25;  % Same lower-bound convention as the published subset.
assert(model.lb(bio)>=0,'Biomass lower bound must be nonnegative.');
coeff=readtable(coefficientFile,'TextType','string','VariableNamingRule','preserve');
assert(all(ismember({'reaction','ec_rxn_name','cofactor_rxn_name'},coeff.Properties.VariableNames)), ...
    'Use the model-specific cofactor coefficient CSV.');
assert(numel(unique(coeff.cofactor_rxn_name))==height(coeff),'Duplicate protein cofactor reactions.');
assert(all(ismember(coeff.ec_rxn_name,string(model.rxns))),'Coefficient table does not match this model.');
model=changeRxnBounds(model,cellstr(coeff.ec_rxn_name),0,'l');
for i=1:height(coeff)
    model=addReaction(model,char(coeff.cofactor_rxn_name(i)), ...
        'reactionFormula',char(coeff.reaction(i)));
end
elements={'K','NNA','CA','MG','MN','ZN','PT','V5A','KL2','RU','SM','NI','PB','LU','BA','NH4','HAI', ...
    'CU','BEF','CO','HEM','FE','FE2','SF4','ALF','F','CL','BR','SE','SAE','SO4','SO3','F3S','FS2','HEA','HEB','HEC','CU1','IC4','V79'};
feForms={'FE','FE2','SF4','HEM','F3S','FS2','HEA','HEB','HEC'};
feAtoms=[1 1 4 1 3 2 1 1 1]; cuForms={'CU','CU1','IC4','V79'};
model=addMetabolite(model,'cofactor_all_fe[c]');
model=addMetabolite(model,'cofactor_all_cu[c]');
for i=1:numel(elements)
    e=elements{i}; reaction=['cofactor' e]; formula=[' => ' reaction];
    k=find(strcmp(feForms,e));
    if ~isempty(k), formula=[formula ' + ' num2str(feAtoms(k)) ' cofactor_all_fe[c]']; end %#ok<AGROW>
    if ismember(e,cuForms), formula=[formula ' + 1 cofactor_all_cu[c]']; end %#ok<AGROW>
    assert(~ismember(reaction,model.rxns),'Pre-existing cofactor supply: %s',reaction);
    model=addReaction(model,reaction,'reactionFormula',formula,'lowerBound',0,'upperBound',1000);
end
model=addReaction(model,'sink_cofactor_all_fe','reactionFormula','cofactor_all_fe[c] =>', ...
    'lowerBound',0,'upperBound',1000);
model=addReaction(model,'sink_cofactor_all_cu','reactionFormula','cofactor_all_cu[c] =>', ...
    'lowerBound',0,'upperBound',1000);
% Preserve the explicit P41440 adjustment in the source research workflow.
% It is model-specific, not a general biological rule.
r=find(strcmp(model.rxns,'MAR04942_REV'));
if ~isempty(r)
    p=find(contains(model.mets,'P41440') & abs(model.S(:,r))>1e-12);
    assert(numel(p)<=1,'Ambiguous P41440 correction.');
    if ~isempty(p), model.S(p,r)=0; end
end
metalNames=["Fe","Cu","Zn","Mg"];
metalRxns=["sink_cofactor_all_fe","sink_cofactor_all_cu","cofactorZN","cofactorMG"];
[ok,metalIdx]=ismember(metalRxns,string(model.rxns));
assert(all(ok) && all(model.lb(metalIdx)>=0),'Missing/nonpositive-direction metal reactions.');
n=numel(model.rxns); A=sparse(model.S); rhs=zeros(size(A,1),1);
if isfield(model,'b'), rhs=model.b(:); end
rowSense=repmat('E',size(A,1),1);
if isfield(model,'csense'), rowSense=upper(char(model.csense(:))); end
if isfield(model,'C') && ~isempty(model.C)
    assert(isfield(model,'d') && isfield(model,'dsense'),'Extra constraints need d/dsense.');
    A=[A;sparse(model.C)]; rhs=[rhs;model.d(:)]; rowSense=[rowSense;upper(char(model.dsense(:)))];
end
assert(all(ismember(rowSense,'ELG')),'Unsupported constraint sense.');
sense=repmat('=',numel(rhs),1); sense(rowSense=='L')='<'; sense(rowSense=='G')='>';
pfA=[A,sparse(size(A,1),n);speye(n),-speye(n);-speye(n),-speye(n)];
pfRhs=[rhs;zeros(2*n,1)]; pfSense=[sense;repmat('<',2*n,1)];
params=struct('OutputFlag',0,'Threads',1,'Method',1,'FeasibilityTol',1e-9, ...
    'OptimalityTol',1e-9,'NumericFocus',2);
flux=nan(n,5); biomass=nan(5,1); maxima=nan(5,1); caps=nan(5,1);
status=repmat("NOT_RUN",5,1); wtSupply=nan(1,4);
for state=1:5
    lb=model.lb(:); ub=model.ub(:);
    if state>1
        if status(1)~="OPTIMAL", break; end
        k=state-1; caps(state)=max(0,wtSupply(k))*metalRatio;
        ub(metalIdx(k))=min(ub(metalIdx(k)),caps(state));
        if ub(metalIdx(k))<lb(metalIdx(k)), status(state)="CAP_BELOW_LB"; continue; end
    end
    obj=zeros(n,1); obj(bio)=1;
    s1=gurobi(struct('A',A,'rhs',rhs,'sense',sense,'obj',obj,'lb',lb,'ub',ub,'modelsense','max'),params);
    if ~strcmp(s1.status,'OPTIMAL'), status(state)="FBA_"+string(s1.status); continue; end
    maxima(state)=s1.x(bio); tol=max(1e-9,1e-9*abs(maxima(state)));
    lb2=lb; ub2=ub; lb2(bio)=max(lb(bio),maxima(state)-tol); ub2(bio)=min(ub(bio),maxima(state)+tol);
    s2=gurobi(struct('A',pfA,'rhs',pfRhs,'sense',pfSense,'obj',[zeros(n,1);ones(n,1)], ...
        'lb',[lb2;zeros(n,1)],'ub',[ub2;inf(n,1)],'modelsense','min'),params);
    if ~strcmp(s2.status,'OPTIMAL'), status(state)="PFBA_"+string(s2.status); continue; end
    v=s2.x(1:n); residual=A*v-rhs;
    residual(sense=='<')=max(residual(sense=='<'),0);
    residual(sense=='>')=min(residual(sense=='>'),0);
    if max([abs(residual);max(lb2-v,0);max(v-ub2,0)])>1e-7
        status(state)="NUMERICAL_REVIEW"; continue;
    end
    if state==1 && v(bio)<=1e-9, status(state)="WT_ZERO_BIOMASS"; break; end
    flux(:,state)=v; biomass(state)=v(bio); status(state)="OPTIMAL";
    if state==1
        wtSupply=v(metalIdx)';
        assert(all(wtSupply>=-1e-9),'Invalid WT metal flux direction.');
    end
end
conditions=["WT",metalNames+string(round(100*metalRatio))];
summary=table(repmat(string(modelName),5,1),conditions(:),["none";metalRxns(:)], ...
    [NaN;wtSupply(:)],caps,maxima,biomass,biomass./biomass(1),status, ...
    repmat(-148.25,5,1),repmat(metalRatio,5,1),'VariableNames', ...
    {'model_name','condition','metal_reaction','WT_metal_flux','metal_cap','FBA_max_biomass', ...
    'pFBA_biomass','biomass_over_WT','status','protein_pool_lb','metal_ratio'});
if ~isfolder(outDir), mkdir(outDir); end
writetable(summary,fullfile(outDir,[modelName '_summary.csv']));
fluxTable=array2table(flux,'VariableNames',cellstr(conditions));
fluxTable=addvars(fluxTable,string(model.rxns(:)),'Before',1,'NewVariableNames','reaction_id');
writetable(fluxTable,fullfile(outDir,[modelName '_fluxes.csv']));
disp(summary);
assert(all(status=="OPTIMAL"),'Some states failed; inspect the saved status column.');
end
