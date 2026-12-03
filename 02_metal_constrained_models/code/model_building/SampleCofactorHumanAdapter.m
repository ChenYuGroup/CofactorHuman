classdef SampleCofactorHumanAdapter < ModelAdapter
    % Parameters are explicit and saved separately for every sample.
    methods
        function obj = SampleCofactorHumanAdapter()
            root=getenv('TUMOR_ECMODEL_SAMPLE_ROOT');
            assert(~isempty(root),'Set TUMOR_ECMODEL_SAMPLE_ROOT first.');
            obj.params=jsondecode(fileread(fullfile(root,'adapter_parameters.json')));
            obj.params.path=root;
        end
        function [spont,names]=getSpontaneousReactions(~,model)
            spont=contains(model.rxnNames,'spontaneous');
            names=model.rxnNames(spont);
        end
    end
end
