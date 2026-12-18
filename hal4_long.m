function hal4_long(subject)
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
spm('defaults', 'FMRI'); % run once to set up SPM for fMRI
addpath(genpath('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/hal_functions')); %adds access to functions folder
sayhihal(); %%% make this minx
pptBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/'];
%Find visits for this participant 
visDirs = wfu_find_dirs('',pptBaseDir); visDirs = visDirs';
remLoc = find(strcmp(visDirs,[pptBaseDir 'longitudinal']));
if ~isempty(remLoc)
    visDirs(remLoc) = [];
end
scanID = [subject ' | ' num2str(length(visDirs)) ' visits'];
StrucLongDir = [pptBaseDir 'longitudinal/structural/'];
FuncLongDir = [pptBaseDir 'longitudinal/functional/'];
wfu_mkdir(StrucLongDir);
wfu_mkdir(FuncLongDir);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Structural Preprocessing %%%%%% %%%%%% %%%%%%
%make longitudinal structural template
% if ~exist([StrucLongDir 'FullTemplate.nii'])

    %calculate blurry average
    fprintf([scanID ' | ~ Making Blurry Structural Template\n']);
    blurryFN = [StrucLongDir 'BlurryTemplate.nii'];
    for visit = 1 : length(visDirs)
        cT1_strip_fns{visit,1} = [visDirs{visit} '/images/structural/cT1_strip_noCSF.nii'];
    end
    cT1_strip_fns_spaced = strjoin(cT1_strip_fns, ' ');
    systemCall = ['AverageImages 3 ' blurryFN ' 0 ' cT1_strip_fns_spaced];
    [~,~] = system(systemCall);

    %align T1_strip_noCSF images to blurry template
    for visit = 1 : length(visDirs)
        fprintf([scanID ' | ~~ Aligning Scan ' num2str(visit) ' to Average Structural\n']);
        %estimate then apply individual to blurry template coregistration
        T1_strip_fns{visit,1} = [visDirs{visit} '/images/structural/T1_strip_noCSF.nii'];
        moveName = 'struc2average_';
        TranslateName{visit} = ants_estimate_coreg(T1_strip_fns{visit},blurryFN,[visDirs{visit} '/images/structural/'],moveName,1);
        blurryRegImg{visit,1} = [T1_strip_fns{visit}(1:end-4) '_regToAverage.nii'];
        ants_apply_coreg(blurryFN,T1_strip_fns{visit},blurryRegImg{visit},TranslateName{visit},1,0);
    end

    fprintf([scanID ' | ~~~ Making Sharp Structural Template\n']);
    %calculate sharp average
    sharpFN = [StrucLongDir 'SharpTemplate.nii'];
    T1_strip_fns_spaced = strjoin(blurryRegImg, ' ');
    systemCall = ['AverageImages 3 ' sharpFN ' 0 ' T1_strip_fns_spaced];
    [~,~] = system(systemCall);

    %get full head T1 images
    for visit = 1 : length(visDirs)
        T1_fns{visit,1} = [visDirs{visit} '/images/structural/T1.nii'];
        blurryRegImg{visit,1} = [T1_fns{visit}(1:end-4) '_regToAverage.nii'];
    end
    
    %align individual scans with blurry template
    for visit = 1 : length(visDirs)
        fprintf([scanID ' | ~~~~ Aligning Full Head ' num2str(visit) ' to Average Structural\n']);
        ants_apply_coreg(blurryFN,T1_fns{visit},blurryRegImg{visit},TranslateName{visit},1,0);
    end
    fprintf([scanID ' | ~~~~~ Making Full Head Average Template\n']);
    %calculate sharp average
    sharpFN = [StrucLongDir 'FullTemplate.nii'];
    T1_fns_spaced = strjoin(blurryRegImg, ' ');
    systemCall = ['AverageImages 3 ' sharpFN ' 0 ' T1_fns_spaced];
    [~,~] = system(systemCall);

     %cleanup unneeded segments (gray matter, air, skull looking things)
    system(['rm -f ' StrucLongDir 'SharpTemplate.nii ' StrucLongDir 'BlurryTemplate.nii']);
    for visit = 1 : length(visDirs)
        remFN{1} = [visDirs{visit} '/images/structural/cT1_strip_noCSF_regToAverage.nii'];
        remFN{2} = [visDirs{visit} '/images/structural/T1_strip_noCSF_regToAverage.nii'];
        remFN{3} = [visDirs{visit} '/images/structural/T1_regToAverage.nii'];
        system(['rm -f ' remFN{1} ' ' remFN{2} ' ' remFN{3}]);
    end
% end

%Strip full template
% if ~exist([StrucLongDir 'FullTemplate_strip.nii'])
    fprintf([scanID ' | ~~~~~~ Skull-Stripping\n']);
    T1fn = [StrucLongDir 'FullTemplate.nii'];
    stripT1fn = [StrucLongDir 'FullTemplate_strip.nii'];
    stripT1maskfn = [StrucLongDir 'FullTemplate_strip_mask.nii'];
    [~,~] = system(['mri_synthstrip -i ' T1fn ' -o ' stripT1fn ' -m ' stripT1maskfn ' --no-csf']);
% end

%Segment FullTemplate
% if ~exist([StrucLongDir 'FullTemplate_strip_noCSF.nii'])
    fprintf([scanID ' | ~~~~~~~ Removing CSF\n']);
    T1fn = [StrucLongDir 'FullTemplate.nii'];
    matlabbatch = spm_segment_job(T1fn); %get segment probability maps
    [~] = evalc("spm_jobman('run',matlabbatch)");
    clear matlabbatch
    csfprob = load_untouch_nii([StrucLongDir 'c3FullTemplate.nii']);
    csfprob.img(csfprob.img<(255*.95)) = 0;
    csfprob.img(csfprob.img>0) = 255; %csfprob is now a binary mask for csf > 95%
    stripT1 = load_untouch_nii([StrucLongDir 'FullTemplate_strip.nii']); 
    stripT1.img(csfprob.img>0) = 0; %remove csf from stripped T1 image
    save_untouch_nii(stripT1,[StrucLongDir 'FullTemplate_strip_noCSF.nii']); %save out noCSF T1 (to be used as ANTs input)
    %apply synth strip mask to segmented images
    synthmask = load_untouch_nii([StrucLongDir 'FullTemplate_strip_mask.nii']);
    wmprob = load_untouch_nii([StrucLongDir 'c2FullTemplate.nii']);
    wmprob.img = wmprob.img .* synthmask.img;
    save_untouch_nii(wmprob,[StrucLongDir 'c2FullTemplate_masked.nii']);
    csfprob = load_untouch_nii([StrucLongDir 'c3FullTemplate.nii']);
    csfprob.img = csfprob.img .* synthmask.img;
    save_untouch_nii(csfprob,[StrucLongDir 'c3FullTemplate_masked.nii']);
    %cleanup unneeded segments (gray matter, air, skull looking things)
    system(['rm -f ' StrucLongDir 'c1FullTemplate.nii ' StrucLongDir 'c2FullTemplate.nii ' StrucLongDir 'c3FullTemplate.nii ' StrucLongDir 'c4FullTemplate.nii ' StrucLongDir 'c5FullTemplate.nii ' StrucLongDir 'FullTemplate_seg8.mat']);
% end

%Warp to MNI152
% if ~exist([StrucLongDir 'wT1.nii'])
    fprintf([scanID ' | ~~~~~~~~ Warping T1 to MNI\n']);
    T1_toWarpFN = [StrucLongDir 'FullTemplate_strip_noCSF.nii'];
    outWarpFieldFN = [StrucLongDir 'ANTs_MNI_'];
    MNI_template = ['/isilon/datalake/lcbn_research/final/' ...
            'software/LCBN/shared_images/Templates_noCSF/MNI_template_noCSF_1mm.nii'];
    % define warp output files
    w  = [StrucLongDir 'ANTs_MNI_Warp.nii'];
    iw = [StrucLongDir 'ANTs_MNI_InverseWarp.nii'];
    a  = [StrucLongDir 'ANTs_MNI_Affine.txt'];
    % calculate warp of T1 to template
    if ~wfu_exist(w) 
        antsCall = ['ANTS 3 -m CC\[' MNI_template ',' T1_toWarpFN ',1,2\] '...
            '-r Gauss\[2,0\] '...
            '-o ' outWarpFieldFN '.nii '...
            '-i 200x100x60x50 -t SyN\[0.5\]']; 
        [~,~] = system(antsCall);
    end
    % warp t1 to template for QC
    wT1 = [StrucLongDir 'wT1.nii'];
    if ~wfu_exist(wT1) 
        antsCall = ['WarpImageMultiTransform 3 ' T1_toWarpFN ' ' wT1 ...
            ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
        [~,~] = system(antsCall);
    end
% end

%Warp 3 tissue type probability maps to standard space
% if ~exist([StrucLongDir 'rwc2FullTemplate_masked.nii']) | ~exist([StrucLongDir 'rwc3FullTemplate_masked.nii']) %skip if the final resliced images are made
    % if ~exist([StrucLongDir 'wc2FullTemplate_masked.nii']) | ~exist([StrucLongDir 'wc3FullTemplate_masked.nii']) %skip if segments are already warped to MNI
        fprintf([scanID ' | ~~~~~~~~~ Warping Tissue Types to MNI\n']);
        % define warp files
        w  = [StrucLongDir 'ANTs_MNI_Warp.nii'];
        a  = [StrucLongDir 'ANTs_MNI_Affine.txt'];
        MNI_template = ['/isilon/datalake/lcbn_research/final/' ...
            'software/LCBN/shared_images/Templates_noCSF/MNI_template_noCSF_1mm.nii'];
        % warp white matter
        c = [StrucLongDir 'c2FullTemplate_masked.nii'];
        wc = [StrucLongDir 'wc2FullTemplate_masked.nii'];
        antsCall = ['WarpImageMultiTransform 3 ' c ' ' wc ...
            ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
        [~,~] = system(antsCall);
        % warp CSF
        c = [StrucLongDir 'c3FullTemplate_masked.nii'];
        wc = [StrucLongDir 'wc3FullTemplate_masked.nii'];
        antsCall = ['WarpImageMultiTransform 3 ' c ' ' wc ...
            ' -R ' MNI_template ' ' w ' ' a ' --use-BSpline'];
        [~,~] = system(antsCall);
        %cleanup
        system(['rm -f ' StrucLongDir 'c2FullTemplate_masked.nii ' StrucLongDir 'c3FullTemplate_masked.nii ']);
    % end
    %reslice white matter, csf segment maps to 445mm
    fprintf([scanID ' | ~~~~~~~~~~ Reslicing Tissue Types to 445\n']);
    matlabbatch{1} = spm_reslice_job([StrucLongDir 'wc2FullTemplate_masked.nii'],'/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii');
    matlabbatch{2} = spm_reslice_job([StrucLongDir 'wc3FullTemplate_masked.nii'],'/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii');
    [~] = evalc("spm_jobman('run',matlabbatch)");
    clear matlabbatch
    %clean up
    system(['rm -f ' StrucLongDir 'wc2FullTemplate_masked.nii ' StrucLongDir 'wc3FullTemplate_masked.nii']);
% end

%%%%%% %%%%%% %%%%%% Functional Preprocessing %%%%%% %%%%%% %%%%%%

%coregister Functional to Participant's Average T1
% if ~exist([FuncLongDir 'BoldAvg.nii'])
    fprintf([scanID ' | ~~~~~~~~~~ ^ Coregistering Functional to Average Structural\n']);

    %estimate then apply bold to average t1 coregistration for each visit
    moveName = 'bold2avgt1_';
    T1fn = [StrucLongDir 'FullTemplate.nii'];
    for visit = 1 : length(visDirs)
        meanrtx_fn = [visDirs{visit} '/images/functional/meanrtxREST_biasCorrected.nii.gz'];
        rtx_fn = [visDirs{visit} '/images/functional/rtxREST.nii'];
        funcImgBaseDir = [visDirs{visit} '/images/functional/'];

        CMmask = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii'];

        TranslateName = ants_estimate_coreg(meanrtx_fn,T1fn,funcImgBaseDir,moveName,1);

        outFN = [funcImgBaseDir 'crtxREST_long.nii'];

        ants_apply_coreg(CMmask,rtx_fn,outFN,TranslateName,1,0);

        %save mean crtx
        bold = load_untouch_nii([funcImgBaseDir 'crtxREST_long.nii']);
        meanBold = mean(bold.img,4);
        bold.img = meanBold;
        bold.hdr.dime.dim(1) = 3;
        bold.hdr.dime.dim(5) = 1;
        save_untouch_nii(bold,[funcImgBaseDir 'meancrtxREST_long.nii']);

        boldFNs{visit} = [funcImgBaseDir 'meancrtxREST_long.nii'];
    end
    %calculate bold average
    avgBold = [FuncLongDir 'BoldAvg.nii'];
    boldFNs_spaced = strjoin(boldFNs, ' ');
    systemCall = ['AverageImages 3 ' avgBold ' 0 ' boldFNs_spaced];
    [~,~] = system(systemCall);
% end

%warp functional to mni template (using previously defined structural warp)
% if ~exist([FuncLongDir 'wBoldAvg.nii'])
    fprintf([scanID ' | ~~~~~~~~~~ ^^ Warping Functional to MNI\n']);

    for visit = 1 : length(visDirs)
        funcImgBaseDir = [visDirs{visit} '/images/functional/'];

        %warp info
        w  = [StrucLongDir 'ANTs_MNI_Warp.nii'];
        a  = [StrucLongDir 'ANTs_MNI_Affine.txt'];
        brainmask = '/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii';
        boldFN = [funcImgBaseDir 'crtxREST_long.nii'];
        nboldFN = [funcImgBaseDir 'wcrtxREST_long.nii']; %new bold file name (warped to standard space)
        %apply ants warp
        antsCall = ['antsApplyTransforms -e 3 -i ' boldFN ' -o ' nboldFN ...
            ' -r ' brainmask ' -t ' w ' -t ' a ' -n BSPLINE'];
        [~,~] = system(antsCall);

        %save mean wcurt
        bold = load_untouch_nii([funcImgBaseDir 'wcrtxREST_long.nii']);
        meanBold = mean(bold.img,4);
        bold.img = meanBold;
        bold.hdr.dime.dim(1) = 3;
        bold.hdr.dime.dim(5) = 1;
        save_untouch_nii(bold,[funcImgBaseDir 'meanwcrtxREST_long.nii']);
        [~] = ants_N4_bias_correction(funcImgBaseDir,'meanwcrtxREST_long'); 
        
        boldFNs{visit} = [funcImgBaseDir 'meanwcrtxREST_long.nii'];
    end
    %calculate bold average
    avgBold = [FuncLongDir 'wBoldAvg.nii'];
    boldFNs_spaced = strjoin(boldFNs, ' ');
    systemCall = ['AverageImages 3 ' avgBold ' 0 ' boldFNs_spaced];
    [~,~] = system(systemCall);
% end

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%run hal cleanup
saybyehal();
for visit = 1 : length(visDirs)
    funcDir = [visDirs{visit} '/images/functional/'];
    hal_cleanup_long(subject,funcDir)
end




