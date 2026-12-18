function  networks_atlas_compCorr(func_path, wm_mask_path, csf_mask_path, motion_params_path, tr, hp_cut, lp_cut, num_pcs, out_path, gsrFlag,gsrMask,atlasFN)
    % RUN_REGBP_PADDED_PIPELINE Two-Step Sequential Denoising for fMRI
    % Includes: Friston 24 Motion Model, 5-PC tCompCor, Un-penalized OLS Regression,
    % Mirror-Padding Edge Protection, and Zero-Lag Butterworth Bandpass Filtering.
    %
    % Inputs:
    %   func_path           - Path to the 4D functional NIfTI file (.nii or .nii.gz)
    %   wm_mask_path        - Path to the 3D White Matter binary mask
    %   csf_mask_path       - Path to the 3D CSF binary mask
    %   motion_params_path  - Path to text/tsv file with 6 rigid-body motion params [T x 6]
    %   tr                  - Repetition Time in seconds (e.g., 2)
    %   hp_cut              - High-pass cutoff in Hz (e.g., 0.008)
    %   lp_cut              - Low-pass cutoff in Hz (e.g., 0.10)
    %   num_pcs             - Number of CompCor PCs to extract (Standard = 5)
    %   out_path            - Output path for QC images and such

    %edited by CM 11.3.2026 to fit with NCANDA and hal

    % =========================================================================
    % 1. LOAD DATA & RESHAPE
    % =========================================================================
    func_img = niftiread(func_path);      
    wm_mask  = niftiread(wm_mask_path);     
    csf_mask = niftiread(csf_mask_path);    
    
    [X, Y, Z, T] = size(func_img);
    func_2d = reshape(func_img, [], T)';   % Shape: [T x Voxels]

    %=========================================================================
    % 2. EXTRACT tCOMPCOR PRINCIPAL COMPONENTS (ADOLESCENT SPECIFIC)
    % =========================================================================
    % Widen the vertical (Z) bounding box from 0.35-0.65 to 0.30-0.70 
    % to capture the full vertical span of tighter teenage ventricles.
    x_range = round(X * 0.30) : round(X * 0.70); 
    y_range = round(Y * 0.35) : round(Y * 0.75); 
    z_range = round(Z * 0.30) : round(Z * 0.65); % Adjusted vertically for younger brains

    ventricle_zone = false(X, Y, Z);
    ventricle_zone(x_range, y_range, z_range) = true;
    bounded_csf_mask = (csf_mask > 0) & ventricle_zone;

    se2d = strel('diamond', 1);
    wm_eroded = false(size(wm_mask));
    csf_eroded = false(size(csf_mask));
    
    % Perform standard erosion
    for z = 1:size(wm_mask, 3)
        wm_eroded(:,:,z)  = imerode(wm_mask(:,:,z) > 0, se2d);
        csf_eroded(:,:,z) = imerode(bounded_csf_mask(:,:,z), se2d); 
    end
    
    % --- NEW: Automated Safety Valve for Small Brain Compartments ---
    % If erosion leaves fewer than 40 CSF voxels, bypass erosion for CSF 
    % but keep the strict ventricle bounding box to prevent gray matter leakage.
    if sum(csf_eroded(:)) < 40
        warning('Using un-eroded ventricle-bounded CSF');
        csf_eroded = bounded_csf_mask; 
    end
    % ------------------------------------------------------------------
       
    out_mask = 2 * double(wm_eroded) + 3 * double(csf_eroded);
    wmMask = load_untouch_nii(wm_mask_path);
    wmMask.img = out_mask;
    save_untouch_nii(wmMask,[out_path 'wm_csf_eroded.nii']);
    % niftiwrite(double(out_mask), fullfile(out_path, 'wm_csf_eroded.nii'), niftiinfo(wm_mask_path));

    %save out png image of wm/csf eroded masks
    % underlay_3d = double(mean(func_img, 4)); 
    % save_qa_img_path = fullfile(out_path, 'qc_eroded_masks_overlay.png');
    % generate_mask_qa_plot(underlay_3d, wm_eroded, csf_eroded, wm_count, csf_count, save_qa_img_path);

    % % Combine the isolated core noise compartments
    noise_roi_flat = (wm_eroded | csf_eroded);

    % Fallback: If constraints are too harsh, use un-eroded bounded maps
    if sum(noise_roi_flat(:)) < num_pcs
        warning('Using un-eroded bounded maps');
        noise_roi_flat = ((wm_mask > 0) | bounded_csf_mask);
    end

    % Extract time-series belonging strictly to the noise compartments
    noise_voxels_ts = func_2d(:, noise_roi_flat(:)); 

    % Center and de-trend the noise voxels before PCA
    noise_voxels_ts = detrend(noise_voxels_ts, 'constant'); 

    % Run Principal Component Analysis
    [~, score, ~] = pca(noise_voxels_ts);
    compcor_regressors = score(:, 1:num_pcs); 

    % =========================================================================
    % 3. GENERATE FRISTON 24-PARAMETER MOTION MODEL
    % =========================================================================
    raw_motion = load(motion_params_path); 
    r_t = raw_motion; r_t_sq = raw_motion.^2;
    r_tm1 = [zeros(1, 6); r_t(1:end-1, :)]; r_tm1_sq = r_tm1.^2;
    friston_24 = [r_t, r_t_sq, r_tm1, r_tm1_sq]; 

    % =========================================================================
    % 4. NOISE REGRESSION (OLS) WITH SCALE-INVARIANT COLLINEARITY PROTECTION
    % =========================================================================
    % Assemble the raw noise columns (WITHOUT the intercept first)
    if ~gsrFlag
        X_noise_raw = [friston_24, compcor_regressors];
    else
        brain_voxels_mask = niftiread(gsrMask) > 0;
        global_signal = mean(func_2d(:, brain_voxels_mask), 2);
        X_noise_raw = [friston_24, compcor_regressors, global_signal];
    end
    
    % Temporary normalization to prevent rref from dropping small-scale columns (like radians)
    X_noise_scaled = X_noise_raw ./ max(abs(X_noise_raw), [], 1);
    X_noise_scaled(isnan(X_noise_scaled)) = 0; % Guard against any absolute zero columns
    
    % Run rref on the normalized noise matrix to find true geometric dependencies
    [~, keep_noise_cols] = rref(X_noise_scaled);
    
    % Reconstruct the final design matrix using the original scale data
    X_design = [ones(T, 1), X_noise_raw(:, keep_noise_cols)];
    
    % % Separate outputs cleanly
    % intercept_col = X_design(:, 1);
    % noise_regressors = X_design(:, 2:end); 

    % Solve cleanly via regular OLS
    B = pinv(X_design) * func_2d; 
    glm_residuals = func_2d - (X_design * B); 

    % set nans to zero
    nan_locs = isnan(glm_residuals);
    glm_residuals(nan_locs) = 0;

    % =========================================================================
    % 5. STEP 2: MIRROR-PADDING & ZERO-LAG BUTTERWORTH FILTER
    % =========================================================================
    fs = 1 / tr;
    nyquist = fs / 2;
    [b, a] = butter(4, [hp_cut, lp_cut] / nyquist, 'bandpass');
    
    % MIRROR PADDING ENGINE:
    % Pad by mirroring 70 volumes (over 1 full wave cycle at 0.008Hz) onto both ends.
    % 'flipud' ensures the boundary joins seamlessly without sharp geometry cliffs.
    pad_len = 70;
    padded_residuals = [flipud(glm_residuals(1:pad_len, :)); ...
                        glm_residuals; ...
                        flipud(glm_residuals(end-(pad_len-1):end, :))]; % Shape: [(T + 140) x Voxels]
    
    % Apply forward-backward filter to the padded dataset [1]
    padded_filtered = filtfilt(b, a, padded_residuals);
    
    % Crop the padding back off, keeping only the stabilized middle 202 volumes [1]
    filtered_residuals = padded_filtered((pad_len + 1):(pad_len + T), :); % Shape: [T x Voxels]

    %mask to keep only voxels in brain mask
    mask = load_untouch_nii(atlasFN);
    pointer = find(mask.img(:)>0);
    maskedTS = filtered_residuals(:,mask.img(:)>0);
    wfu_init_nd([out_path 'TS.nd'],size(maskedTS'),'double');
    wfu_write_nd([out_path 'TS.nd'],maskedTS', {1:size(maskedTS',1), 1:size(maskedTS',2)});

    %get atlas values
    atlasTS = nan(max(mask.img(:)),size(maskedTS',2));
    for i = 1 : max(mask.img(:))
        atlasTS(i,:) = mean(filtered_residuals(:,mask.img(:)==i),2);
    end
    writematrix(atlasTS,[out_path 'atlasTS.csv']);

    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

    %%%%%% %%%%%% %%%%%% Network Stuff - MST Approach %%%%%% %%%%%% %%%%%%
    %%% Make Network
    % fprintf([scanID ' | ##### & Generating Network (MST)\n']);
    AijDir = [out_path '/Aij_250_MST/'];
    wfu_mkdir(AijDir);
    %run correlations
    corrMat = corr(maskedTS);
    %retain only positive edges
    corrMat(corrMat<0) = 0;
    %zero out diagonal
    corrMat(1:length(corrMat)+1:end) = 0;
    %shift Corrmat for MST
    corrMatInv = 1-corrMat;
    %find MST
    Aij_mst = full(logical(adjacency((minspantree(graph(corrMatInv,'upper','omitselfloops'))))));
    mstEdges = corrMat(Aij_mst);
    %S = ln(N) / ln(k)
    S = 2.5; %density threshold
    N = length(pointer); %voxels (nodes) in brain mask
    k = exp(log(N)/S); %average node degree
    Kfin = round(k*N); %Number of total edges to keep
    %find cutoff for 'Kstrong' without MST
    sortEdges = sort(corrMat(:),'descend');
    cutoff = sortEdges(Kfin); %this cutoff would be used if weaker edges did not need to be included to make MST
    %find number of edges that are below cutoff (number of strong edges needing
    %to be removed to compensate for MST)
    strongK = length(find(corrMat(:)>=cutoff));
    forcedEdges = length(find(mstEdges<cutoff));
    Kcurr = strongK + forcedEdges; %current K equals strong edges plus forced edges
    iterCount = 0;
    while (Kcurr > Kfin) & (iterCount<100)
        %adjust cutoff
        extraEdges = Kcurr - Kfin;
        strongK = strongK - extraEdges; %adjust number of strong edges to keep
        cutoff = sortEdges(strongK);
        forcedEdges = length(find(mstEdges<cutoff));
        Kcurr = strongK + forcedEdges;
        iterCount = iterCount + 1;
    end
    corrMat(corrMat>=cutoff) = 1;
    corrMat(corrMat<1) = 0;
    Aij = logical(corrMat)+Aij_mst;
    Aij(Aij>0) = 1;%combine strong edges with MST
    Aij = logical(Aij);
    uAij = triu(Aij);
    Aij = uAij + uAij'; %ensure symmetry
    save([AijDir 'Aij.mat'],'Aij');
    % CC = clustering_coef_bu(trAij);
    % Eg = efficiency_bin(trAij);
    % K = sum(sum(Aij))/2;
    % Nc = length(pointer);
    % save([AijDir '_NetInfo.mat'],'Nc','K','pointer');
    %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
    %%% Make Community Landscape
    % fprintf([scanID ' | ##### && Landscaping (MST)\n']);
    %run Leiden algorithm
    system(['/isilon/datalake/lcbn_research/final/software/LCBN/miniconda3/bin/python leiden_wrapper_mst.py ' AijDir 'Aij.mat' ' ' AijDir 'communities_leiden.csv']);
    %map communities to brain
    Landscape = mask;
    Landscape.img = zeros(size(Landscape.img));
    opts = delimitedTextImportOptions('NumVariables',2);
    opts.VariableNames = {'community','voxels'};
    Mod = readtable([AijDir 'communities_leiden.csv'],opts);
    for mod = 1 : height(Mod)
        comNum = mod + 1;
        voxIDstr = Mod.voxels{mod};
        voxIDpy = str2num(strrep(voxIDstr,'''',''));
        voxID = voxIDpy+1;

        Landscape.img(pointer(voxID)) = comNum;
    end
    save_untouch_nii(Landscape,[AijDir '/Landscape.nii']); %save out landscape nifti
end
