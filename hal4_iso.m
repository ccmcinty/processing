function hal4_iso(subject,visit)
%Clayton's version of shagIt to be used on NCANDA data (baseline through
%year 10 followup).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% *notes/questions:
% - The resulting images for this are fine to use for cross sectional
% analyses. For longitudinal analyses, it would be better to use the
% longitudinal registration from 'hal2_long.m'
%
% STEPS:
% I.   Structural
%       1. Skull Strip (synth strip)
%       2. Segment Original T1, Remove CSF from Stripped Image
%       3. Calculate ANTs Warp
%       4. Warp Segments to MNI 
%       6. Reslice segments to 445
%
% II.  Functional
%       1. (x) Chop first 5 volumes
%       2. (t) Slice Timing
%       3. (r) Realignment
%       4. (u) Fieldmap / B0 distortion correction
%       5. (c) Coregister to T1 (adds suffix 'iso' to indicate this
%              registration is based solely on this time point)
%       6. (w) Apply ANTs warp
%       7. (s) Smooth final image
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%setup
scanID = [subject ' | ' visit];
spm('defaults', 'FMRI'); % run once to set up SPM for fMRI
addpath(genpath('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/hal_functions')); %adds access to functions folder
sayhihal(); %%% make this minx
strucImgBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/images/structural/']; %location of raw structural data for current scan
funcImgBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/images/functional/']; %location of raw functional data for current scan
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Structural Preprocessing %%%%%% %%%%%% %%%%%%

%Skull-Strip using SynthStrip
if ~exist([strucImgBaseDir 'T1_strip.nii'])
    fprintf([scanID ' | * Skull-Stripping\n']);
    T1fn = [strucImgBaseDir 'T1.nii'];
    stripT1fn = [strucImgBaseDir 'T1_strip.nii'];
    stripT1maskfn = [strucImgBaseDir 'T1_strip_mask.nii'];
    [~,~] = system(['mri_synthstrip -i ' T1fn ' -o ' stripT1fn ' -m ' stripT1maskfn ' --no-csf']);
end

%SPM Segmentation (get CSF and subtract from stripped T1 pre-ANTs)
if ~exist([strucImgBaseDir 'T1_strip_noCSF.nii'])
    fprintf([scanID ' | ** Removing CSF\n']);
    T1fn = [strucImgBaseDir 'T1.nii'];
    matlabbatch = spm_segment_job(T1fn); %get segment probability maps
    [~] = evalc("spm_jobman('run',matlabbatch)");
    clear matlabbatch
    csfprob = load_untouch_nii([strucImgBaseDir 'c3T1.nii']);
    csfprob.img(csfprob.img<(255*.95)) = 0;
    csfprob.img(csfprob.img>0) = 255; %csfprob is now a binary mask for csf > 95%
    stripT1 = load_untouch_nii([strucImgBaseDir 'T1_strip.nii']); 
    stripT1.img(csfprob.img>0) = 0; %remove csf from stripped T1 image
    save_untouch_nii(stripT1,[strucImgBaseDir 'T1_strip_noCSF.nii']); %save out noCSF T1 (to be used as ANTs input)
    %apply synth strip mask to segmented images
    synthmask = load_untouch_nii([strucImgBaseDir 'T1_strip_mask.nii']);
    wmprob = load_untouch_nii([strucImgBaseDir 'c2T1.nii']);
    wmprob.img = wmprob.img .* synthmask.img;
    save_untouch_nii(wmprob,[strucImgBaseDir 'c2T1_masked.nii']);
    csfprob = load_untouch_nii([strucImgBaseDir 'c3T1.nii']);
    csfprob.img = csfprob.img .* synthmask.img;
    save_untouch_nii(csfprob,[strucImgBaseDir 'c3T1_masked.nii']);
    %cleanup unneeded segments (gray matter, air, skull looking things)
    system(['rm -f ' strucImgBaseDir 'c2T1.nii ' strucImgBaseDir 'c3T1.nii ' strucImgBaseDir 'c4T1.nii ' strucImgBaseDir 'c5T1.nii ' strucImgBaseDir 'T1_seg8.mat']);
    % system(['rm -f ' strucImgBaseDir 'c1T1.nii ' strucImgBaseDir 'c2T1.nii ' strucImgBaseDir 'c3T1.nii ' strucImgBaseDir 'c4T1.nii ' strucImgBaseDir 'c5T1.nii ' strucImgBaseDir 'T1_seg8.mat']);
end

% %Calculate ANTs warp to MNI template and apply to T1 image
% if ~exist([strucImgBaseDir 'wT1.nii'])
%     fprintf([scanID ' | *** Warping T1 to MNI\n']);
%     T1_toWarpFN = [strucImgBaseDir 'T1_strip_noCSF.nii'];
%     outWarpFieldFN = [strucImgBaseDir 'ANTs_MNI_'];
%     MNI_template = ['/isilon/datalake/lcbn_research/final/' ...
%             'software/LCBN/shared_images/Templates_noCSF/MNI_template_noCSF_1mm.nii'];
%     % define warp output files
%     w  = [strucImgBaseDir 'ANTs_MNI_Warp.nii'];
%     iw = [strucImgBaseDir 'ANTs_MNI_InverseWarp.nii'];
%     a  = [strucImgBaseDir 'ANTs_MNI_Affine.txt'];
%     % calculate warp of T1 to template
%     if ~wfu_exist(w) 
%         antsCall = ['ANTS 3 -m CC\[' MNI_template ',' T1_toWarpFN ',1,2\] '...
%             '-r Gauss\[2,0\] '...
%             '-o ' outWarpFieldFN '.nii '...
%             '-i 200x100x60x50 -t SyN\[0.5\]']; 
%         [~,~] = system(antsCall);
%     end
%     % warp t1 to template for QC
%     wT1 = [strucImgBaseDir 'wT1.nii'];
%     if ~wfu_exist(wT1) 
%         antsCall = ['WarpImageMultiTransform 3 ' T1_toWarpFN ' ' wT1 ...
%             ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
%         [~,~] = system(antsCall);
%     end
% end
% 
% if ~exist([strucImgBaseDir 'cT1_strip_noCSF.nii'])
%     fprintf([scanID ' | **** Coregistering T1 to MNI\n']);
%     T1_toCoregFN = [strucImgBaseDir 'T1_strip_noCSF.nii'];
%     MNI_template = ['/isilon/datalake/lcbn_research/final/' ...
%         'software/LCBN/shared_images/Templates_noCSF/MNI_template_noCSF_1mm.nii'];
% 
%     %%coregister T1 to template
%     %estimate then apply bold to t1 coregistration
%     moveName = 'native2mni_';
%     T1fn = [strucImgBaseDir 'T1_strip_noCSF.nii'];
%     TranslateName = ants_estimate_coreg(T1fn,MNI_template,strucImgBaseDir,moveName,1);
%     outFN = [strucImgBaseDir 'cT1_strip_noCSF.nii'];
%     ants_apply_coreg(MNI_template,T1fn,outFN,TranslateName,1,0);
%     T1_toWarpFN = outFN;
% end
% 
% if ~exist([strucImgBaseDir 's4wT1.nii'])
%     fprintf([scanID ' | ***** Smoothing Warped T1\n']);
% 
%     inFN = [strucImgBaseDir 'wT1.nii'];
%     kernel = [4 4 4];
%     matlabbatch = spm_smooth4_job(inFN,kernel);
%     [~] = evalc("spm_jobman('run',matlabbatch)");
%     clear matlabbatch
% 
% end
% 
% %Warp 3 tissue type probability maps to standard space
% if ~exist([strucImgBaseDir 'rwc2T1_masked.nii']) | ~exist([strucImgBaseDir 'rwc3T1_masked.nii']) %skip if the final resliced images are made
%     if ~exist([strucImgBaseDir 'wc2T1_masked.nii']) | ~exist([strucImgBaseDir 'wc3T1_masked.nii']) %skip if segments are already warped to MNI
%         fprintf([scanID ' | ****** Warping Tissue Types to MNI\n']);
%         % define warp files
%         w  = [strucImgBaseDir 'ANTs_MNI_Warp.nii'];
%         a  = [strucImgBaseDir 'ANTs_MNI_Affine.txt'];
%         MNI_template = ['/isilon/datalake/lcbn_research/final/' ...
%             'software/LCBN/shared_images/Templates_noCSF/MNI_template_noCSF_1mm.nii'];
%         % warp white matter
%         c = [strucImgBaseDir 'c2T1_masked.nii'];
%         wc = [strucImgBaseDir 'wc2T1_masked.nii'];
%         antsCall = ['WarpImageMultiTransform 3 ' c ' ' wc ...
%             ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
%         [~,~] = system(antsCall);
%         % warp CSF
%         c = [strucImgBaseDir 'c3T1_masked.nii'];
%         wc = [strucImgBaseDir 'wc3T1_masked.nii'];
%         antsCall = ['WarpImageMultiTransform 3 ' c ' ' wc ...
%             ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
%         [~,~] = system(antsCall);
%         %cleanup
%         system(['rm -f ' strucImgBaseDir 'c2T1_masked.nii ' strucImgBaseDir 'c3T1_masked.nii ']);
%     end
%     %reslice white matter, csf segment maps to 445mm
%     fprintf([scanID ' | ******* Reslicing Tissue Types to 445\n']);
%     matlabbatch{1} = spm_reslice_job([strucImgBaseDir 'wc2T1_masked.nii'],'/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii');
%     matlabbatch{2} = spm_reslice_job([strucImgBaseDir 'wc3T1_masked.nii'],'/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii');
%     [~] = evalc("spm_jobman('run',matlabbatch)");
%     clear matlabbatch
%     %clean up
%     system(['rm -f ' strucImgBaseDir 'wc2T1_masked.nii ' strucImgBaseDir 'wc3T1_masked.nii']);
% end
% 
% %%%%%% %%%%%% %%%%%% Functional Preprocessing %%%%%% %%%%%% %%%%%%
% 
% %load in raw functional image so info can be grabbed
% rawFuncImg = load_untouch_nii([funcImgBaseDir 'REST.nii']);
% 
% %cut first 5 volumes of NCANDA scan (should be 269 remaining)
% if ~exist([funcImgBaseDir 'xREST.nii'])                         %'x' indicates first 5 volumes have been cut
%     fprintf([scanID ' | ******* ^ Cutting First 5 Volumes\n']);
%     boldFN = [funcImgBaseDir 'REST.nii'];
%     funcImg = load_untouch_nii(boldFN);
%     funcImg.img = rawFuncImg.img(:,:,:,6:274);
%     funcImg.hdr.dime.dim(5) = 269;
%     %also convert image to type single (rather than int16)
%     funcImg.img = single(funcImg.img);
%     funcImg.hdr.dime.datatype = 16;
%     funcImg.hdr.dime.bitpix = 32;
%     save_nii(funcImg,[funcImgBaseDir 'xREST.nii']); 
% end
% 
% %slice time correction
% if ~exist([funcImgBaseDir 'txREST.nii'])                    %'t' indicates slice time correction has been applied
%     fprintf([scanID ' | ******* ^^ Slice Timing Correction\n']);
%     inFN = [funcImgBaseDir 'xREST.nii'];
%     nSlices = size(rawFuncImg.img,3);
%     tr = 2.2;
%     ta = tr-(tr/nSlices);
%     sliceOrder = [1:2:nSlices 2:2:nSlices];
%     refSlice = 1;
%     prefix = 't';                                             
%     matlabbatch = spm_slicetime_job(inFN,nSlices,tr,ta,sliceOrder,refSlice,prefix);
%     [~] = evalc("spm_jobman('run',matlabbatch)");
%     clear matlabbatch
% end
% 
% %realignment to first volume (movement correction)
% if ~exist([funcImgBaseDir 'meanrtxREST.nii'])                     %'r' indicates volumes have been realigned to the first volume
%     fprintf([scanID ' | ******* ^^^ Realigning to First Volume\n']);
%     inFN = [funcImgBaseDir 'txREST.nii'];
%     matlabbatch = spm_realign_job(inFN);
%     [~] = evalc("spm_jobman('run',matlabbatch)");
%     clear matlabbatch
% 
%      %save mean rtx
%     bold = load_untouch_nii([funcImgBaseDir 'rtxREST.nii']);
%     meanBold = mean(bold.img,4);
%     bold.img = meanBold;
%     bold.hdr.dime.dim(1) = 3;
%     bold.hdr.dime.dim(5) = 1;
%     save_untouch_nii(bold,[funcImgBaseDir 'meanrtxREST.nii']);
%     % [~] = ants_N4_bias_correction(funcImgBaseDir,'meanrtxREST');
% end
% 
% % %B0 correction (field map)
% % if ~exist([funcImgBaseDir 'urtREST.nii'])                  %'u' indicates B0 distortion correction has been done
% %     fprintf([scanID ' | ***** ^^^^ B0 Distortion Correction\n']);
% % 
% %     boldFN = [funcImgBaseDir 'rtREST.nii'];
% %     bold_biasCorr_fn = [funcImgBaseDir 'meanrtREST_biasCorrected.nii.gz'];
% % 
% %     %get mask of brain from magnitude image
% %     magnitudeFN = [funcImgBaseDir 'fmm-1.nii'];
% %     stripAnatFN = [funcImgBaseDir 'magBrain.nii'];
% %     stripAnatMaskFN = [funcImgBaseDir 'magBrain_mask.nii'];
% %     [~,~] = system(['mri_synthstrip -i ' magnitudeFN ' -o ' stripAnatFN ' -m ' stripAnatMaskFN ' --no-csf']);
% % 
% %     % %calculate coregistration of field maps to bold image
% %     % moveName = 'bold2fmm_';
% %     % TranslateName = ants_estimate_coreg(bold_biasCorr_fn,magnitudeFN,funcImgBaseDir, moveName,1);
% % 
% %     if exist([funcImgBaseDir 'fmr-1.nii']) %Real/Imaginary Approach
% % 
% %         shortrealFN = [funcImgBaseDir 'fmr-1.nii'];
% %         longrealFN = [funcImgBaseDir 'fmr-2.nii'];
% %         shortimagFN = [funcImgBaseDir 'fmi-1.nii'];
% %         longimagFN = [funcImgBaseDir 'fmi-2.nii'];
% % 
% %         % shortrealFNc = [funcImgBaseDir 'fmr-1_toBOLD.nii'];
% %         % longrealFNc = [funcImgBaseDir 'fmr-2_toBOLD.nii'];
% %         % shortimagFNc = [funcImgBaseDir 'fmi-1_toBOLD.nii'];
% %         % longimagFNc = [funcImgBaseDir 'fmi-2_toBOLD.nii'];
% %         % fmmbrainFNc  = [funcImgBaseDir 'magBrain_mask_toBOLD.nii'];
% % 
% %         % ants_apply_coreg(bold_biasCorr_fn,shortrealFN,shortrealFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,longrealFN,longrealFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,shortimagFN,shortimagFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,longimagFN,longimagFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,stripAnatMaskFN,fmmbrainFNc,TranslateName,2,1);
% % 
% %         %make voxel displacement map
% %         matlabbatch = fieldmap_RI_job(shortrealFN,shortimagFN,longrealFN,longimagFN,boldFN); %make vdm (original images)
% %         [~] = evalc("spm_jobman('run',matlabbatch)");
% %         clear matlabbatch
% % 
% %         %mask voxel displacement map
% %         vdm = load_untouch_nii([funcImgBaseDir 'vdm5_fmr-1.nii']);
% %         mask = load_untouch_nii(stripAnatMaskFN);
% %         maskedImg = vdm;
% %         maskedImg.img = vdm.img .* int16(mask.img);
% %         save_untouch_nii(maskedImg,[funcImgBaseDir 'masked_vdm.nii']);        
% % 
% %         %apply voxel displacement maps
% %         vdmFN = [funcImgBaseDir 'masked_vdm.nii']; %from SPM fieldmap toolbox
% %         % vdmFN = [funcImgBaseDir 'preluded_phasediff.nii']; %from SPM fieldmap toolbox
% %         matlabbatch = apply_vdm_job(boldFN,vdmFN);            
% %         FieldMap_applyvdm(matlabbatch{1}.spm.tools.fieldmap.applyvdm);   %apply vdm
% %         clear matlabbatch
% % 
% %     elseif exist([funcImgBaseDir 'fmp-1.nii'])  %Phase/Magnitude Approach
% % 
% %         phaseFN = [funcImgBaseDir 'fmp-1.nii'];
% % 
% %         % phaseFNc = [funcImgBaseDir 'fmp-1_toBOLD.nii'];
% %         % magnitudeFNc = [funcImgBaseDir 'fmm-1_toBOLD.nii'];
% %         % fmmbrainFNc  = [funcImgBaseDir 'magBrain_mask_toBOLD.nii'];
% %         % 
% %         % ants_apply_coreg(bold_biasCorr_fn,phaseFN,phaseFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,magnitudeFN,magnitudeFNc,TranslateName,1,1);
% %         % ants_apply_coreg(bold_biasCorr_fn,stripAnatMaskFN,fmmbrainFNc,TranslateName,2,1);
% % 
% %         %make voxel displacement map
% %         matlabbatch = fieldmap_PM_job(phaseFN,magnitudeFN,boldFN); %make vdm (original images)
% %         [~] = evalc("spm_jobman('run',matlabbatch)");
% %         clear matlabbatch
% % 
% %         %mask voxel displacement map
% %         vdm = load_untouch_nii([funcImgBaseDir 'vdm5_scfmp-1.nii']);
% %         mask = load_untouch_nii(stripAnatMaskFN);
% %         maskedImg = vdm;
% %         maskedImg.img = vdm.img .* int16(mask.img);
% %         maskedImg.img = maskedImg.img * -1;         %flip the image... by default it is backwards and further distorts image
% %         vdmFN = [funcImgBaseDir 'masked_vdm.nii'];
% %         save_untouch_nii(maskedImg,vdmFN);        
% % 
% %         %apply voxel displacement maps
% %         matlabbatch = apply_vdm_job(boldFN,vdmFN);            
% %         FieldMap_applyvdm(matlabbatch{1}.spm.tools.fieldmap.applyvdm);   %apply vdm
% %         clear matlabbatch
% %     end
% % end
% 
% %coregister Functional to Native T1 & reslice Functional to itself
% if ~exist([funcImgBaseDir 'meancrtxREST_iso.nii'])
%     fprintf([scanID ' | ******* ^^^^ Coregistering Functional to T1\n']);
% 
%     %N4 Bias correction of mean bold image to assist w coregistration
%     bold_biasCorr_fn = ants_N4_bias_correction(funcImgBaseDir,'meanrtxREST');
% 
%     %estimate then apply bold to t1 coregistration
%     moveName = 'bold2t1_';
%     T1fn = [strucImgBaseDir 'T1.nii'];
%     TranslateName = ants_estimate_coreg(bold_biasCorr_fn,T1fn,funcImgBaseDir,moveName,1);
%     boldFN = [funcImgBaseDir 'rtxREST.nii'];
%     outFN = [funcImgBaseDir 'crtxREST_iso.nii'];
%     ants_apply_coreg(bold_biasCorr_fn,boldFN,outFN,TranslateName,1,0);
% 
%       %save mean rtx
%     bold = load_untouch_nii([funcImgBaseDir 'crtxREST_iso.nii']);
%     meanBold = mean(bold.img,4);
%     bold.img = meanBold;
%     bold.hdr.dime.dim(1) = 3;
%     bold.hdr.dime.dim(5) = 1;
%     save_untouch_nii(bold,[funcImgBaseDir 'meancrtxREST_iso.nii']);
% end
% 
% %warp functional to mni template (using previously defined structural warp)
% if ~exist([funcImgBaseDir 'wcrtxREST_iso.nii'])
%     fprintf([scanID ' | ******* ^^^^^ Warping Functional to MNI\n']);
% 
%     %warp info
%     w  = [strucImgBaseDir 'ANTs_MNI_Warp.nii'];
%     a  = [strucImgBaseDir 'ANTs_MNI_Affine.txt'];
%     brainmask = '/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii';
%     boldFN = [funcImgBaseDir 'crtxREST_iso.nii'];
%     nboldFN = [funcImgBaseDir 'wcrtxREST_iso.nii']; %new bold file name (warped to standard space)
%     %apply ants warp
%     antsCall = ['antsApplyTransforms -e 3 -i ' boldFN ' -o ' nboldFN ...
%         ' -r ' brainmask ' -t ' w ' -t ' a ' -n BSPLINE'];
%     [~,~] = system(antsCall);
% 
%     %save mean wcurt
%     bold = load_untouch_nii([funcImgBaseDir 'wcrtxREST_iso.nii']);
%     meanBold = mean(bold.img,4);
%     bold.img = meanBold;
%     bold.hdr.dime.dim(1) = 3;
%     bold.hdr.dime.dim(5) = 1;
%     save_untouch_nii(bold,[funcImgBaseDir 'meanwcrtxREST_iso.nii']);
%     % [~] = ants_N4_bias_correction(funcImgBaseDir,'meanwrtREST_iso');
% end
% 
% % %caclulate image tsnr in native space, then warp to mni
% % if ~exist([funcImgBaseDir 'tSNR_native.nii']) | ~exist([funcImgBaseDir 'tSNR_standard.nii'])
% %     fprintf([scanID ' | ****** ^^^^^^^ Calculating tSNR (native + standard)\n']);
% % 
% %     %calculate native tsnr
% %     bold = load_untouch_nii([funcImgBaseDir 'curtxREST.nii']);
% %     meanBold = mean(bold.img,4);
% %     stdBold = std(bold.img,0,4);
% %     tsnr = bold;
% %     tsnr.img = meanBold ./ stdBold;
% %     tsnr.hdr.dime.dim(1) = 3;
% %     tsnr.hdr.dime.dim(5) = 1;
% %     save_untouch_nii(tsnr,[funcImgBaseDir 'tSNR_native.nii']);
% % 
% %     %warp native tsnr to standard space
% %     w  = [strucImgBaseDir 'ANTs_MNI_Warp.nii'];
% %     a  = [strucImgBaseDir 'ANTs_MNI_Affine.txt'];
% %     brainmask = '/isilon/datalake/lcbn_research/final/NCANDA/hal/code/binaryMask_shen_aal2_noBrainStem_445.nii';
% %     inFN = [funcImgBaseDir 'tSNR_native.nii'];
% %     outFN = [funcImgBaseDir 'tSNR_standard.nii']; %new bold file name (warped to standard space)
% %     %apply ants warp
% %     antsCall = ['antsApplyTransforms -e 3 -i ' inFN ' -o ' outFN ...
% %         ' -r ' brainmask ' -t ' w ' -t ' a ' -n NearestNeighbor'];
% %     [~,~] = system(antsCall);
% % end
% 
% if ~exist([funcImgBaseDir 'means4wcrtxREST_iso.nii'])
%     fprintf([scanID ' | ******* ^^^^^^ Smoothing Final Functional\n']);
% 
%     inFN = [funcImgBaseDir 'wcrtxREST_iso.nii'];
%     kernel = [4 4 4];
%     matlabbatch = spm_smooth4_job(inFN,kernel);
%     [~] = evalc("spm_jobman('run',matlabbatch)");
%     clear matlabbatch
% 
%     %save mean rtx
%     bold = load_untouch_nii([funcImgBaseDir 's4wcrtxREST_iso.nii']);
%     meanBold = mean(bold.img,4);
%     bold.img = meanBold;
%     bold.hdr.dime.dim(1) = 3;
%     bold.hdr.dime.dim(5) = 1;
%     save_untouch_nii(bold,[funcImgBaseDir 'means4wcrtxREST_iso.nii']);
%     [~] = ants_N4_bias_correction(funcImgBaseDir,'means4wcrtxREST_iso');
% 
% end