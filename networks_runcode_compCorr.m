close all
clear all
clc
% =========================================================================
% This script runs our newest network pipeline that does not perform motion
% scrubbing.
%
% Includes: Friston 24 Motion Model, 5-PC aCompCor, Un-penalized OLS Regression,
% Mirror-Padding Edge Protection, and Zero-Lag Butterworth Bandpass Filtering.
%
% *Modified by CM 11.3.2026 for NCANDA hal file names and folder structure
% =========================================================================
% data = readtable('/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/demographics_10y_checkVoxD_long.csv');
data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/hal/analyses/' ...
    'Clayton/HSMM_w_covs/Aim2/ICA_TS/InTable.csv']);
subs = data.Subs;
visits = data.Visits;

% % first, remove external graph function
% temp = which('graph');
% temp = fileparts(fileparts(temp));
% if contains(temp, 'externalSoftware')
%     rmpath(genpath(temp));
% end

% pipeline settings
tr = 2.2;
hp_cut = 0.008;
lp_cut = 0.09;
num_pcs = 5;

% gsr mask (from RL)
gsrMask = ['/isilon/datalake/lcbn_research/final/software/LCBN/' ...
    'shared_images/Templates_noCSF/MNI_445mm_noCSF_filled_v3.nii'];

% finalMask = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/code/' ...
%     'BrainMask_CM.nii'];

% loop over all subjects
% parpool(5);
for scan = 213 %1:length(subs)

    funcFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
        '' subs{scan} '/' visits{scan} '/images/functional/s8wcrtxREST_long.nii'];
    wmFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
        '' subs{scan} '/longitudinal/structural/wmMask.nii'];
    csfFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
        '' subs{scan} '/longitudinal/structural/csfMask.nii'];
    mparFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
        '' subs{scan} '/' visits{scan} '/images/functional/rp_txREST.txt'];

    % if input data exists...
    if exist(funcFN, 'file') && exist(wmFN, 'file') && exist(csfFN, 'file') && exist(mparFN, 'file')

        % %voxel-based
        % baseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
        %     '' subs{scan} '/' visits{scan} '/networks/voxel_compCorr_long/'];
        % wfu_mkdir(baseDir);
        % networks_voxel_compCorr(funcFN, wmFN, csfFN, mparFN, tr, hp_cut, lp_cut, num_pcs,baseDir,1,gsrMask,finalMask);

        %atlas-based
        atlasFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/code/' ...
            'shaefer100_7net_tian_S1_subcortical_445mm.nii'];
        % atlasFN = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/code/' ...
        %     'SupervisedStates_forDerek/rYale_268_MNI_445mm_warpFromColin.nii'];
        baseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
            '' subs{scan} '/' visits{scan} '/networks/schaefertian116_compCorr_longSmooth/'];
        wfu_mkdir(baseDir);
        % try
        networks_atlas_compCorr(funcFN, wmFN, csfFN, mparFN, tr, hp_cut, lp_cut, num_pcs,baseDir,1,gsrMask,atlasFN);
        % end
    end
end

