function cfg=ecmodel_config(configFile)
% Edit a COPY of config.example.json; no machine-specific paths are committed.
codeDir=fileparts(mfilename('fullpath'));
repoRoot=fileparts(fileparts(fileparts(codeDir)));
if nargin<1, configFile=fullfile(codeDir,'config.local.json'); end
assert(isfile(configFile),'Copy config.example.json to config.local.json and fill installation paths.');
settings=jsondecode(fileread(configFile));
required={'cobraRoot','ravenRoot','geckoRoot','humanGemRoot','gurobiMatlab'};
for k=1:numel(required)
    field=required{k};
    assert(isfield(settings,field),'Missing setting: %s',field);
    cfg.(field)=resolvePath(repoRoot,settings.(field));
    assert(isfolder(cfg.(field)),'Dependency directory missing: %s',cfg.(field));
end
cfg.dataRoot=fullfile(codeDir,'example');
cfg.outputRoot=fullfile(repoRoot,'generated','model_building');
cfg.prepFile=fullfile(repoRoot,'local_inputs','prepData.mat');
cfg.complexFile=fullfile(repoRoot,'local_inputs','complexInfo.mat');
cfg.referenceDataRoot=fullfile(repoRoot,'local_inputs','gecko_cache');
cfg.conventionalModel=fullfile(cfg.humanGemRoot,'model','Human-GEM.yml');
cfg.workers=1; cfg.threshold=1; cfg.initSeries='1+0';
cfg.initializeCobra=false; cfg.sampleIndices=1; cfg.stage='all'; cfg.resume=true;
cfg.adapterParameters=jsondecode(fileread(fullfile(codeDir,'adapter_parameters.json')));
paths={'dataRoot','outputRoot','prepFile','complexFile','referenceDataRoot','conventionalModel'};
for k=1:numel(paths)
    f=paths{k}; if isfield(settings,f), cfg.(f)=resolvePath(repoRoot,settings.(f)); end
end
values={'workers','threshold','initSeries','initializeCobra','sampleIndices','stage','resume'};
for k=1:numel(values)
    f=values{k}; if isfield(settings,f), cfg.(f)=settings.(f); end
end
assert(cfg.workers>=1 && cfg.workers==fix(cfg.workers),'workers must be a positive integer.');
end

function p=resolvePath(root,p)
p=char(p);
if isempty(regexp(p,'^([A-Za-z]:[\\/]|/|\\\\)','once')), p=fullfile(root,p); end
end
