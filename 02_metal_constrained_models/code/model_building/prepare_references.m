function prepare_references(cfg)
% Prepare external Human-GEM/ComplexPortal inputs once. May take hours.
% This downloads reference annotations through the installed toolboxes.
if nargin<1, cfg=ecmodel_config(); end
addpath(genpath(cfg.cobraRoot)); addpath(genpath(cfg.ravenRoot));
addpath(genpath(fullfile(cfg.geckoRoot,'src')));
addpath(genpath(fullfile(cfg.humanGemRoot,'code'))); addpath(cfg.gurobiMatlab);
changeCobraSolver('gurobi','LP',0,-1); changeCobraSolver('gurobi','MILP',0,-1);
setRavenSolver('gurobi');
ensureFolder(fileparts(cfg.prepFile)); ensureFolder(fileparts(cfg.complexFile));
ensureFolder(cfg.referenceDataRoot);
if ~isfile(cfg.prepFile)
    human=readYAMLmodel(cfg.conventionalModel);
    tasks=fullfile(cfg.humanGemRoot,'data','metabolicTasks','metabolicTasks_Essential.txt');
    reactions=fullfile(cfg.humanGemRoot,'model','reactions.tsv');
    prepData=prepHumanModelForftINIT(human,false,tasks,reactions);
    assert(all(startsWith(string(prepData.refModel.genes),'ENSG')), ...
        'Reference must retain Ensembl IDs.');
    save(cfg.prepFile,'prepData','-v7');
end
if ~isfile(cfg.complexFile)
    referenceRoot=fullfile(fileparts(cfg.complexFile),'reference_adapter');
    ensureFolder(fullfile(referenceRoot,'data'));
    parameters=cfg.adapterParameters; parameters.path=referenceRoot;
    parameters.convGEM=cfg.conventionalModel;
    fid=fopen(fullfile(referenceRoot,'adapter_parameters.json'),'w');
    assert(fid>=0,'Cannot write reference adapter parameters.');
    fprintf(fid,'%s',jsonencode(parameters)); fclose(fid);
    oldRoot=getenv('TUMOR_ECMODEL_SAMPLE_ROOT');
    oldAdapter=ModelAdapterManager.getDefault(); oldFile='';
    if ~isempty(oldAdapter), oldFile=which(class(oldAdapter)); end
    cleanup=onCleanup(@() restore(oldRoot,oldFile)); %#ok<NASGU>
    setenv('TUMOR_ECMODEL_SAMPLE_ROOT',referenceRoot);
    adapter=ModelAdapterManager.setDefault(fullfile(fileparts(mfilename('fullpath')),'SampleCofactorHumanAdapter.m'));
    complexInfo=getComplexData(9606,adapter);
    assert(~isempty(complexInfo),'No complex annotations returned.');
    save(cfg.complexFile,'complexInfo','-v7');
end
fprintf('Reference inputs are available. New database versions can change rebuilt models.\n');
end

function ensureFolder(p)
if ~isfolder(p), mkdir(p); end
end

function restore(root,adapterFile)
setenv('TUMOR_ECMODEL_SAMPLE_ROOT',root);
ModelAdapterManager.setDefault(adapterFile);
end
