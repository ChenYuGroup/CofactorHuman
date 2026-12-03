function run_tumor_ecmodels(cfg)
% One ftINIT + one ecModel per RNA-seq sample, without batchSize.
% Call: cfg=ecmodel_config(); run_tumor_ecmodels(cfg)
% XML = conventional ftINIT GEM; YML/XLSX = enzyme-constrained model.
if nargin < 1, cfg = ecmodel_config(); end
codeDir = fileparts(mfilename('fullpath'));
oldDir = pwd; cleanupDir = onCleanup(@() cd(oldDir)); %#ok<NASGU>
oldSampleRoot = getenv('TUMOR_ECMODEL_SAMPLE_ROOT');
mkdirIfNeeded(cfg.outputRoot);
mkdirIfNeeded(fullfile(cfg.outputRoot,'logs'));
diaryFile = fullfile(cfg.outputRoot,'logs',['run_' datestr(now,'yyyymmdd_HHMMSS') '.log']);
diary(diaryFile); cleanupDiary = onCleanup(@() diary('off')); %#ok<NASGU>
fprintf('Started: %s\nOutput: %s\n',datestr(now),cfg.outputRoot);
addpath(codeDir);
addpath(genpath(cfg.cobraRoot));
addpath(genpath(fullfile(cfg.geckoRoot,'src')));
addpath(genpath(cfg.ravenRoot));
addpath(genpath(fullfile(cfg.humanGemRoot,'code')));
addpath(cfg.gurobiMatlab);
if cfg.initializeCobra
    cd(cfg.cobraRoot); initCobraToolbox(false); cd(codeDir);
end
required = {'ftINIT','getHumanGEMINITSteps','ModelAdapterManager', ...
    'makeEcModel','applyComplexData','getECfromGEM','getECfromDatabase', ...
    'fuzzyKcatMatching','findMetSmiles','writeDLKcatInput','runDLKcat', ...
    'readDLKcatOutput','mergeDLKcatAndFuzzyKcats','selectKcatValue', ...
    'getKcatAcrossIsozymes','getStandardKcat','applyKcatConstraints', ...
    'exportModel','saveEcModel','exportToExcelFormat','getEnvironment', ...
    'restoreEnvironment','setRavenSolver','changeCobraSolver'};
paths = cellfun(@which,required,'UniformOutput',false);
assert(all(~cellfun(@isempty,paths)),'Missing required functions: %s', ...
    strjoin(required(cellfun(@isempty,paths)),', '));
previousAdapter=ModelAdapterManager.getDefault();
previousAdapterFile='';
if ~isempty(previousAdapter), previousAdapterFile=which(class(previousAdapter)); end
cleanupAdapter=onCleanup(@() restoreAdapter(previousAdapterFile,oldSampleRoot)); %#ok<NASGU>
writetable(table(string(required(:)),string(paths(:)), ...
    'VariableNames',{'function_name','resolved_path'}), ...
    fullfile(cfg.outputRoot,'function_paths.csv'));
P = load(cfg.prepFile,'prepData'); C = load(cfg.complexFile,'complexInfo');
assert(isfield(P,'prepData') && isfield(P.prepData,'refModel'),'Invalid prepData.');
assert(isfield(C,'complexInfo'),'complexInfo variable not found.');
prepData = P.prepData; complexInfo = C.complexInfo;
modelGenes = regexprep(string(prepData.refModel.genes(:)),'\.\d+$','');
assert(all(startsWith(modelGenes,'ENSG')),'prepData reference model must use Ensembl gene IDs.');
manifest = readtable(fullfile(cfg.dataRoot,'sample_manifest.csv'), ...
    'TextType','string','VariableNamingRule','preserve');
requiredColumns={'cell_line','sample_id','file','sha256'};
assert(all(ismember(requiredColumns,manifest.Properties.VariableNames)), ...
    'Manifest requires cell_line, sample_id, file, sha256.');
assert(height(manifest)>0,'Manifest is empty.');
assert(all(strlength(manifest.cell_line)>0 & strlength(manifest.sample_id)>0), ...
    'Cell-line/sample identifiers must be nonempty.');
assert(numel(unique(manifest.sample_id))==height(manifest),'Duplicate sample IDs.');
names = manifest.cell_line + "__" + manifest.sample_id;
safeNames = regexprep(names,'[^A-Za-z0-9_.-]','_');
assert(numel(unique(safeNames))==numel(names),'Filename collision.');
idx = cfg.sampleIndices;
if isempty(idx), idx = 1:height(manifest); end
assert(all(idx>=1 & idx<=height(manifest) & fix(idx)==idx),'Invalid sampleIndices.');
assert(numel(unique(idx))==numel(idx),'Repeated sampleIndices.');
samples = cell(height(manifest),1); coverage = zeros(height(manifest),3);
for i = 1:height(manifest)
    tpmFile = fullfile(cfg.dataRoot,char(manifest.file(i)));
    actualHash = fileSHA256(tpmFile);
    assert(strcmpi(actualHash,manifest.sha256(i)),'TPM checksum mismatch: %s',tpmFile);
    T = readtable(tpmFile,'FileType','text','Delimiter','\t','TextType','string', ...
        'VariableNamingRule','preserve');
    genes = regexprep(string(T.gene_id(:)),'\.\d+$','');
    levels = double(T.TPM);
    assert(all(isfinite(levels) & levels>=0),'Invalid TPM: %s',tpmFile);
    assert(numel(unique(genes))==numel(genes),'Duplicate gene IDs: %s',tpmFile);
    % Use each FULL single-sample file, not the 19,885-gene intersection.
    % Missing measured genes are not fabricated as zero; RAVEN handles
    % model genes absent from transcrData as unmeasured.
    samples{i} = struct('genes',{cellstr(genes)},'tissues',{{char(names(i))}}, ...
        'levels',levels(:),'threshold',cfg.threshold);
    coverage(i,:) = [numel(genes),sum(ismember(modelGenes,genes)),numel(modelGenes)];
    assert(coverage(i,2)>0,'No gene overlap with prepData: %s',names(i));
end
coverageTable = table(names,coverage(:,1),coverage(:,2),coverage(:,3), ...
    coverage(:,2)./coverage(:,3),'VariableNames', ...
    {'sample_name','measured_genes','matched_model_genes','total_model_genes','model_gene_coverage'});
writetable(coverageTable,fullfile(cfg.outputRoot,'gene_coverage.csv'));
writetable(manifest,fullfile(cfg.outputRoot,'input_sample_manifest.csv'));
prepHash = fileSHA256(cfg.prepFile); complexHash = fileSHA256(cfg.complexFile);
save(fullfile(cfg.outputRoot,'run_configuration.mat'),'cfg','manifest','prepHash','complexHash');
fid=fopen(fullfile(cfg.outputRoot,'reference_model.txt'),'w');
fprintf(fid,'Source: %s\nprepData SHA256: %s\nReference reactions: %d\nReference genes: %d\n', ...
    cfg.prepFile,prepHash,numel(prepData.refModel.rxns),numel(modelGenes)); fclose(fid);
[dockerStatus,dockerMessage] = dockerReady();
fprintf('Docker preflight status %d: %s\n',dockerStatus,dockerMessage);
save(fullfile(cfg.outputRoot,'preflight.mat'),'dockerStatus','dockerMessage','coverageTable');
if strcmpi(cfg.stage,'preflight')
    fprintf('Preflight complete: %d samples validated.\n',height(manifest)); return
end
assert(any(strcmpi(cfg.stage,{'all','ftinit','ecmodel'})),'Invalid cfg.stage.');
% Installed COBRA supports runtime-only solver selection (-1), without
% triggering initCobraToolbox's Git/submodule updater. Validate Gurobi with
% a real tiny MILP immediately afterwards.
for solverType={'LP','MILP','QP','MIQP'}
    changeCobraSolver('gurobi',solverType{1},0,-1);
end
testProblem=struct('A',sparse(1),'obj',1,'rhs',1,'sense','<', ...
    'lb',0,'ub',1,'vtype','B','modelsense','max');
testResult=gurobi(testProblem,struct('OutputFlag',0,'Threads',1));
assert(strcmp(testResult.status,'OPTIMAL') && abs(testResult.x-1)<1e-8, ...
    'Gurobi MILP validation failed.');
save(fullfile(cfg.outputRoot,'solver_validation.mat'),'testResult');
setRavenSolver('gurobi');
environment = getEnvironment();
ftDir = fullfile(cfg.outputRoot,'ftinit'); mkdirIfNeeded(ftDir);
ftLogs=fullfile(cfg.outputRoot,'logs','ftinit'); mkdirIfNeeded(ftLogs);
if any(strcmpi(cfg.stage,{'all','ftinit'}))
    pool=gcp('nocreate');
    if isempty(pool)
        cluster=parcluster('local');
        cluster.JobStorageLocation=fullfile(cfg.outputRoot,'parpool_jobs');
        mkdirIfNeeded(cluster.JobStorageLocation);
        pool=parpool(cluster,cfg.workers);
    else
        fprintf('Using existing pool with %d workers (requested %d).\n',pool.NumWorkers,cfg.workers);
    end
    % No batches, no second redundant reconstruction loop.
    parfor j=1:numel(idx)
        i=idx(j);
        buildOneFtinit(i,char(names(i)),char(safeNames(i)),samples{i},prepData, ...
            environment,cfg,ftDir,ftLogs,prepHash,char(manifest.sha256(i)));
    end
end
if any(strcmpi(cfg.stage,{'all','ecmodel'}))
    [dockerStatus,dockerMessage]=dockerReady();
    if dockerStatus~=0
        writeSummary(cfg,manifest,names,safeNames);
        error('TumorPipeline:DockerUnavailable', ...
            ['ftINIT results are preserved. Docker engine is unavailable to this MATLAB process. ' ...
             'Start Docker Desktop (Linux containers), then rerun cfg.stage=''ecmodel''. Details: %s'],dockerMessage);
    end
    % Serial GECKO/DLKcat, as in the original code. Per-sample workspace
    % also prevents fixed DLKcat filenames from leaking between samples.
    for j=1:numel(idx)
        i=idx(j);
        buildOneEcmodel(char(names(i)),char(safeNames(i)),complexInfo,cfg, ...
            ftDir,prepHash,complexHash,char(manifest.sha256(i)));
    end
end

writeSummary(cfg,manifest,names,safeNames);
fprintf('Run finished: %s. Check run_summary.csv and per-sample error logs.\n',datestr(now));
end

function [status,message]=dockerReady()
[exitCode,message]=system('docker info --format "{{.ServerVersion}}"');
% Some Windows launchers return exit code 0 while printing a pipe error.
isVersion=~isempty(regexp(strtrim(message),'^\d+\.\d+\.\d+','once'));
status=double(exitCode~=0 || ~isVersion);
end

function restoreAdapter(adapterFile,oldRoot)
setenv('TUMOR_ECMODEL_SAMPLE_ROOT',oldRoot);
if isempty(adapterFile), ModelAdapterManager.setDefault([]);
else, ModelAdapterManager.setDefault(adapterFile); end
end

function buildOneFtinit(i,name,safeName,data,prepData,environment,cfg,outDir,logDir,prepHash,inputHash)
logFile=fullfile(logDir,[safeName '.txt']);
diary(logFile); cleanup=onCleanup(@() diary('off')); %#ok<NASGU>
matFile=fullfile(outDir,[safeName '.mat']); xmlFile=fullfile(outDir,[safeName '.xml']);
completeFile=fullfile(outDir,[safeName '.complete.mat']);
signature=struct('sample',name,'inputSHA256',inputHash,'prepSHA256',prepHash, ...
    'threshold',cfg.threshold,'initSeries',cfg.initSeries);
try
    if cfg.resume && isfile(matFile)
        old=load(matFile,'signature');
        assert(isfield(old,'signature') && isequal(old.signature,signature), ...
            'Checkpoint configuration differs. Use a new outputRoot.');
        if isfile(completeFile) && isfile(xmlFile) && fileBytes(xmlFile)>0
            fprintf('SKIP ftINIT %s\n',name); return
        end
        old=load(matFile,'tmpModel'); tmpModel=old.tmpModel;
    else
        restoreEnvironment(environment);
        % restoreEnvironment also restores RAVENSOLVER; avoid concurrent
        % writes to the user's MATLAB preference file from all workers.
        global RAVENSOLVER
        assert(strcmp(RAVENSOLVER,'gurobi'),'Worker Gurobi environment was not restored.');
        fprintf('[%d] ftINIT %s\n',i,name);
        tmpModel=ftINIT(prepData,name,[],[],data,{}, ...
            getHumanGEMINITSteps(cfg.initSeries),false,true,[]);
        assert(~isempty(tmpModel.rxns),'ftINIT returned an empty model.');
        tmpModel.description=name; tmpModel.id=['sample_' strrep(safeName,'-','_')];
        save(matFile,'tmpModel','signature','-v7');
    end
    exportModel(tmpModel,xmlFile);
    assert(fileBytes(xmlFile)>0,'Empty ftINIT XML export.');
    save(completeFile,'signature');
    fprintf('SUCCESS ftINIT %s\n',name);
catch ME
    report=getReport(ME,'extended','hyperlinks','off');
    fid=fopen(fullfile(logDir,[safeName '.error.txt']),'w'); fprintf(fid,'%s',report); fclose(fid);
    warning('TumorPipeline:FtinitFailed','%s: %s',name,ME.message);
end
end

function buildOneEcmodel(name,safeName,complexInfo,cfg,ftDir,prepHash,complexHash,inputHash)
root=fullfile(cfg.outputRoot,'ecmodels',safeName);
mkdirIfNeeded(root); mkdirIfNeeded(fullfile(root,'data')); mkdirIfNeeded(fullfile(root,'models'));
logDir=fullfile(cfg.outputRoot,'logs','ecmodel'); mkdirIfNeeded(logDir);
diary(fullfile(logDir,[safeName '.txt'])); cleanup=onCleanup(@() diary('off')); %#ok<NASGU>
stage='load_ftinit';
signature=struct('sample',name,'inputSHA256',inputHash,'prepSHA256',prepHash, ...
    'complexSHA256',complexHash,'threshold',cfg.threshold,'initSeries',cfg.initSeries, ...
    'adapterParameters',cfg.adapterParameters);
completeFile=fullfile(root,'complete.mat'); finalMat=fullfile(root,'models',[safeName '.mat']);
finalYml=fullfile(root,'models',[safeName '.yml']); finalXlsx=fullfile(root,'models',[safeName '.xlsx']);
try
    if cfg.resume && isfile(completeFile) && isfile(finalMat) && isfile(finalYml) && isfile(finalXlsx)
        done=load(completeFile,'signature');
        assert(isfield(done,'signature') && isequal(done.signature,signature), ...
            'Completed model configuration differs. Use a new outputRoot.');
        if fileBytes(finalYml)>0 && fileBytes(finalXlsx)>0, fprintf('SKIP ecModel %s\n',name); return; end
    end
    matFile=fullfile(ftDir,[safeName '.mat']); xmlFile=fullfile(ftDir,[safeName '.xml']);
    assert(isfile(matFile) && isfile(xmlFile) && isfile(fullfile(ftDir,[safeName '.complete.mat'])), ...
        'Completed ftINIT checkpoint/XML missing. See ftINIT error log.');
    saved=load(matFile,'tmpModel','signature');
    assert(strcmp(saved.signature.inputSHA256,inputHash) && strcmp(saved.signature.prepSHA256,prepHash) ...
        && saved.signature.threshold==cfg.threshold && strcmp(saved.signature.initSeries,cfg.initSeries), ...
        'ftINIT checkpoint does not match current inputs/configuration.');
    % MAT checkpoint retains original RAVEN annotations without an XML round-trip.
    model=saved.tmpModel;
    stage='prepare_adapter';
    referenceFiles={'uniprot.tsv','kegg.tsv','smilesDB.tsv','uniprotConversion.tsv', ...
        'uniprot_to_ensembl.tsv','uniprot_and_ensembl.tsv','pseudoRxns.tsv','DLKcatIgnoreMets.tsv','ComplexPortal.json'};
    for k=1:numel(referenceFiles)
        source=fullfile(cfg.referenceDataRoot,referenceFiles{k});
        destination=fullfile(root,'data',referenceFiles{k});
        if isfile(source) && ~isfile(destination), copyfile(source,destination); end
    end
    % Do not copy the project DLKcat.tsv: it belongs to another model.
    parameters=cfg.adapterParameters;
    parameters.path=root;
    parameters.convGEM=cfg.conventionalModel;
    fid=fopen(fullfile(root,'adapter_parameters.json'),'w');
    assert(fid>=0,'Cannot save adapter parameters.');
    fprintf(fid,'%s',jsonencode(parameters)); fclose(fid);
    setenv('TUMOR_ECMODEL_SAMPLE_ROOT',root);
    adapterFile=fullfile(fileparts(mfilename('fullpath')),'SampleCofactorHumanAdapter.m');
    adapter=ModelAdapterManager.setDefault(adapterFile);
    stage='makeEcModel'; [ecModel,noUniprot]=makeEcModel(model,false,adapter);
    [ecModel,foundComplex,proposedComplex]=applyComplexData(ecModel,complexInfo);
    ecModel=getECfromGEM(ecModel);
    noEC=cellfun(@isempty,ecModel.ec.eccodes);
    ecModel=getECfromDatabase(ecModel,noEC,[],adapter);
    stage='fuzzyKcatMatching'; kcatList_fuzzy=fuzzyKcatMatching(ecModel,[],adapter);
    [ecModel,noSMILES]=findMetSmiles(ecModel,adapter);
    stage='DLKcat';
    dlkcatInput=writeDLKcatInput(ecModel,[],adapter,[],[],true);
    % Local GECKO writer emits no header, while its DLKcat.py skips the
    % first line. Add the expected header so the first prediction is kept.
    ensureDLKcatHeader(fullfile(root,'data','DLKcat.tsv'),ecModel.ec.rxns);
    save(fullfile(root,'before_DLKcat.mat'),'ecModel','kcatList_fuzzy','signature','-v7');
    runDLKcat(adapter);
    % DLKcat.py emits no header; readDLKcatOutput also skips one line.
    ensureDLKcatHeader(fullfile(root,'data','DLKcat.tsv'),ecModel.ec.rxns);
    assert(countTSVRows(fullfile(root,'data','DLKcat.tsv'))==size(dlkcatInput,2), ...
        'DLKcat output is incomplete: input/output record counts differ.');
    kcatList_DLKcat=readDLKcatOutput(ecModel,[],adapter);
    stage='kcat_constraints';
    kcatList_merged=mergeDLKcatAndFuzzyKcats(kcatList_DLKcat,kcatList_fuzzy);
    ecModel=selectKcatValue(ecModel,kcatList_merged);
    ecModel=getKcatAcrossIsozymes(ecModel);
    [ecModel,rxnsMissingGPR,standardMW,standardKcat]=getStandardKcat(ecModel,adapter);
    ecModel=applyKcatConstraints(ecModel);
    ecModel.Name=name; ecModel.name=name; ecModel.description=name;
    ecModel.id=['ec_' strrep(safeName,'-','_')];
    stage='export';
    save(finalMat,'ecModel','signature','noUniprot','foundComplex','proposedComplex', ...
        'noSMILES','rxnsMissingGPR','standardMW','standardKcat', ...
        'kcatList_fuzzy','kcatList_DLKcat','kcatList_merged','-v7');
    % saveEcModel prefixes adapter.params.path/models: supply only a basename.
    saveEcModel(ecModel,[safeName '.yml'],adapter);
    exportToExcelFormat(ecModel,finalXlsx);
    assert(fileBytes(finalYml)>0 && fileBytes(finalXlsx)>0,'Model export is empty.');
    finishedAt=datestr(now); save(completeFile,'signature','finishedAt');
    fprintf('SUCCESS ecModel %s\n',name);
catch ME
    report=getReport(ME,'extended','hyperlinks','off');
    fid=fopen(fullfile(logDir,[safeName '.error.txt']),'w');
    fprintf(fid,'Stage: %s\n%s',stage,report); fclose(fid);
    warning('TumorPipeline:EcmodelFailed','%s (%s): %s',name,stage,ME.message);
end
end

function ensureDLKcatHeader(p,rxns)
contents=fileread(p);
first=regexp(contents,'[^\t\r\n]+','match','once');
assert(~isempty(first),'Empty DLKcat file: %s',p);
if ismember(first,rxns)
    temporary=[p '.header.tmp']; fid=fopen(temporary,'w');
    assert(fid>=0,'Cannot create %s',temporary);
    fprintf(fid,'Reaction\tGene\tSubstrate\tSMILES\tSequence\tkcat\n');
    fwrite(fid,contents,'char'); fclose(fid);
    movefile(temporary,p,'f');
else
    assert(strcmpi(first,'Reaction') || strcmpi(first,'rxn'), ...
        'Unrecognized first row in DLKcat file: %s',p);
end
end

function n=countTSVRows(p)
fid=fopen(p,'r'); assert(fid>=0,'Cannot open %s',p);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
fgetl(fid); n=0; % Skip the checked header.
line=fgetl(fid);
while ischar(line)
    if ~isempty(strtrim(line)), n=n+1; end
    line=fgetl(fid);
end
end

function writeSummary(cfg,manifest,names,safeNames)
n=height(manifest); hasXML=false(n,1); hasYML=false(n,1); hasXLSX=false(n,1); complete=false(n,1);
for i=1:n
    s=char(safeNames(i)); root=fullfile(cfg.outputRoot,'ecmodels',s);
    hasXML(i)=isfile(fullfile(cfg.outputRoot,'ftinit',[s '.xml'])) ...
        && isfile(fullfile(cfg.outputRoot,'ftinit',[s '.complete.mat']));
    hasYML(i)=isfile(fullfile(root,'models',[s '.yml']));
    hasXLSX(i)=isfile(fullfile(root,'models',[s '.xlsx']));
    complete(i)=isfile(fullfile(root,'complete.mat')) && hasXML(i) && hasYML(i) && hasXLSX(i);
end
writetable(table(manifest.cell_line,manifest.sample_id,names,hasXML,hasYML,hasXLSX,complete, ...
    'VariableNames',{'cell_line','sample_id','sample_name','ftinit_xml','ecmodel_yml','ecmodel_xlsx','complete'}), ...
    fullfile(cfg.outputRoot,'run_summary.csv'));
fprintf('ftINIT XML %d/%d; complete ecModels %d/%d\n',sum(hasXML),n,sum(complete),n);
end

function mkdirIfNeeded(p)
if ~isfolder(p), mkdir(p); end
end

function n=fileBytes(p)
d=dir(p); assert(~isempty(d),'Missing file: %s',p); n=d(1).bytes;
end

function h=fileSHA256(p)
fid=fopen(p,'rb'); assert(fid>=0,'Cannot open %s',p);
cleanup=onCleanup(@() fclose(fid)); %#ok<NASGU>
md=java.security.MessageDigest.getInstance('SHA-256');
while ~feof(fid), bytes=fread(fid,1024*1024,'*uint8'); md.update(bytes); end
h=lower(reshape(dec2hex(typecast(md.digest(),'uint8'),2).',1,[]));
end
