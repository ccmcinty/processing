function [bias_corrected_fn] = ants_N4_bias_correction(funcImgBaseDir,mean_bold_fn)

% 1. Threshold higher than the mean (using a multiplier of 1.5 instead of 1)
systemCall = ['ImageMath 3 ' funcImgBaseDir mean_bold_fn '_biasCorrStep1.nii.gz ' ... %output step 1 mask
    'ThresholdAtMean ' funcImgBaseDir mean_bold_fn '.nii 2']; %input mean bold for coregistering
[~,~] = system(systemCall);
% # 2. Fill any dark holes inside the brain tissue caused by the higher threshold
systemCall = ['ImageMath 3 ' funcImgBaseDir mean_bold_fn '_biasCorrStep2.nii.gz ' ... %output step 2 mask
    'FillHoles ' funcImgBaseDir mean_bold_fn '_biasCorrStep1.nii.gz']; %input step 1 mask
[~,~] = system(systemCall);
% # 3. Extract ONLY the single largest connected object (this drops disconnected background noise/ghosts)
systemCall = ['ImageMath 3 ' funcImgBaseDir mean_bold_fn '_brainMask.nii.gz ' ... %output final brain mask estimate
    'GetLargestComponent ' funcImgBaseDir mean_bold_fn '_biasCorrStep2.nii.gz']; %input step 2 mask
[~,~] = system(systemCall);
bias_corrected_fn = [funcImgBaseDir mean_bold_fn '_biasCorrected.nii.gz'];
systemCall = ['N4BiasFieldCorrection ' ...
    '-d 3 ' ...
    '-i ' funcImgBaseDir mean_bold_fn '.nii ' ... %mean image
    '-x ' funcImgBaseDir mean_bold_fn '_brainMask.nii.gz ' ... %estimated brain mask
    '-o ' bias_corrected_fn  ' '... %output bias corrected image
    '-s 2 ' ...
    '-c [50x50x50x50,0.000001] ' ...
    '-v 0'];
[~,~] = system(systemCall);




end

