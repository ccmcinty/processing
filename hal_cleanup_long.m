function hal_cleanup_long(subject,funcImgBaseDir)
%Clayton's version of shagIt to be used on NCANDA data (baseline through
%year 10 followup).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% *notes/questions:
% 
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%setup
scanID = [subject];
addpath(genpath('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/hal_functions'));

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Functional Cleanup %%%%%% %%%%%% %%%%%%
fprintf([scanID ' | Functional Clean-Up\n']);

%delete unwanted files
remFNs = {'meanwcrtxREST_long_brainMask.nii.gz' ...
    'meanwcrtxREST_long_biasCorrStep1.nii.gz' ...
    'meanwcrtxREST_long_biasCorrStep2.nii.gz'};
remtxt = '';
for i = 1 : length(remFNs)
    remtxt = [remtxt ' ' funcImgBaseDir remFNs{i}];
end
system(['rm -f' remtxt]);

