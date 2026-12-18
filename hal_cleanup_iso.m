function hal_cleanup_iso(subject,visit)
%Clayton's version of shagIt to be used on NCANDA data (baseline through
%year 10 followup).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% *notes/questions:
% 
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%setup
scanID = [subject ' | ' visit];
addpath(genpath('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/hal_functions'));
saybyehal();
funcImgBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/images/functional/']; %location of raw functional data for current scan
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Functional Cleanup %%%%%% %%%%%% %%%%%%
fprintf([scanID ' | Functional Clean-Up\n']);

%delete unwanted files
remFNs = {'xREST.nii',...
    'txREST.nii',...
    'crtxREST_iso.nii',...
    'meanrtxREST_brainMask.nii.gz',...
    'meanrtxREST_biasCorrStep1.nii.gz',...
    'meanrtxREST_biasCorrStep2.nii.gz',...
    'means4wcrtxREST_iso_biasCorrStep1.nii.gz',...
    'means4wcrtxREST_iso_biasCorrStep2.nii.gz',...
    'means4wcrtxREST_iso_brainMask.nii.gz',...
    'txREST.mat'};
remtxt = '';
for i = 1 : length(remFNs)
    remtxt = [remtxt ' ' funcImgBaseDir remFNs{i}];
end
system(['rm -f' remtxt]);

