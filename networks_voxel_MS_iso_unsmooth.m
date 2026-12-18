function networks_voxel_MS_iso_unsmooth(subject,visit)
% Does "networks" for NCANDA 
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% *notes/questions:
%  - 
%
% STEPS:
% I.   Signal Processsing
%       1. 12-parameter regression (movement and derivatives)
%       2. Bandpass filter
%       3. Tissue Type Regression (GM,WM, CSF)
%       4. Motion Scrubbing 
%
% II.  Network Generation
%       1. Correlaton Matrix
%       2. Thresholding (S=2.5)
%       3. Truncate Aijs
%       4. Leiden Community Detection (in python)
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%setup directories
scanID = [subject ' | ' visit];
strucImgBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/images/structural/']; %location of raw structural data for current scan
funcImgBaseDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/images/functional/']; %location of raw functional data for current scan

NetDir = ['/isilon/datalake/lcbn_research/final/NCANDA/hal/networks_v4/' ...
    subject '/' visit '/networks/voxel_MS/']; %location of networks output
wfu_mkdir(NetDir);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Set Up (continued) %%%%%% %%%%%% %%%%%%
fprintf([scanID ' | # Setting Up\n']);

%make wetBrainMask (brain mask + csf, wm tissue masks)
brainstemCerebellumMask = load_untouch_nii('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/rdrawn_cerebellum_brainstem_mask_MNI.nii');
subcorticalMask = load_untouch_nii('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/tian_subcortical_mask.nii');
wmProb = load_untouch_nii([strucImgBaseDir 'rwc2T1_masked.nii']);
wmProb.img(wmProb.img >= .95) = 1;
wmProb.img(wmProb.img < 1) = 0;
remLocs = intersect(find(wmProb.img(:)==1),find(brainstemCerebellumMask.img(:)==1));
wmProb.img(remLocs) = 0;
remLocs = intersect(find(wmProb.img(:)==1),find(subcorticalMask.img(:)==1));
wmProb.img(remLocs) = 0;
point_wm = find(wmProb.img==1);
save_untouch_nii(wmProb,[funcImgBaseDir 'wmMask.nii']);
csfProb = load_untouch_nii([strucImgBaseDir 'rwc3T1_masked.nii']);
csfProb.img(csfProb.img >= .95) = 1;
csfProb.img(csfProb.img < 1) = 0;
point_csf = find(csfProb.img==1);
save_untouch_nii(csfProb,[funcImgBaseDir 'csfMask.nii']);
brainMask = load_untouch_nii('/isilon/datalake/lcbn_research/final/NCANDA/hal/code/BrainMask_CM.nii');
pointer = find(brainMask.img==1);
wetBrainMask = brainMask;
wetBrainMask.img = brainMask.img + csfProb.img + wmProb.img;
wetBrainMask.img(wetBrainMask.img>0) = 1;
save_untouch_nii(wetBrainMask,[funcImgBaseDir 'wetMask.nii']);

% Get pointer for wet brain mask (brain + wm + csf)
tpointer = find(wetBrainMask.img==1);

% Sanity Check - Make sure bold dimensions are same as mask
bold = load_untouch_nii([funcImgBaseDir 'wcrtxREST_iso.nii']);
if bold.hdr.dime.dim(2) ~= 46 || bold.hdr.dime.dim(3) ~= 55 || bold.hdr.dime.dim(4) ~= 37
    error('BOLD input file has different dimensions than mask.');
end

% Make TS matrix
TS = nan(length(tpointer),bold.hdr.dime.dim(5));
for vol = 1 : bold.hdr.dime.dim(5)
    volbold = bold.img(:,:,:,vol);
    TS(:,vol) = volbold(tpointer);
end

%see if there are any missing values in bold TS - if so, remove voxels
[r,c] = find(TS==0);
r = unique(r);
TS(r,:) = [];
tpointer(r) = [];

%mean center TS at 0
meanmeanTS = mean(mean(TS));
preTS = TS;
TS_MEAN = mean(TS,2); %get the pre-networks mean values for later adjustment
TS = TS - ones(1,269).*mean(TS,2); %hard-coding to 269, the number of volumes in NCANDA scans at this stage
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Signal Processing %%%%%% %%%%%% %%%%%%
%%% Motion Correction (12 parameters) %%%
fprintf([scanID ' | ## Motion Regressions\n']);
%gather MPar (position and derivative)
position = load([funcImgBaseDir 'rp_txREST.txt']);
deriv = diff(position);
deriv = [zeros(1,6) ; deriv];
MPar = [position,deriv]; %combine position and movement vals
MPar(:,[4:6,10:12]) = MPar(:,[4:6,10:12]) .* 50; % covert radians to mm using circle with 50mm radius
writematrix(MPar,[NetDir 'MPar.txt']); %save out MPar file
%mean-center MPar (cMPar)
cMPar = MPar - ones(269,1)*(sum(MPar,1)/269); %hard-coding to 269, the number of volumes in NCANDA scans at this stage
%Regress out MPar (code here is essentially the same as 'xnet_regression.m')
beta = pinv(cMPar) * TS';
TSm = TS' - cMPar*beta;
TSm = TSm'; %TSm is the residual time series (BOLD with position/movement regressed out)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %Plot TS for specified voxel (plotVox) before and after motion regression
% f = figure; f.Position =[100 100 800 400]; 
% subplot(2,1,1); hold on
% plotVox = 10000;
% plot(TS(plotVox,:),'k');
% plot(TSm(plotVox,:),'r');
% subplot(2,1,2); hold on;
% plot(sum(abs(MPar(:,1:6)')),'b');
% plot(sum(abs(MPar(:,7:12)')),'g');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Band Pass Filter (with Padding) %%%
fprintf([scanID ' | ### BP Filtering\n']);
%mean center TSm at 0
TSm = TSm - ones(1,269).*mean(TSm,2); %hard-coding to 269, the number of volumes in NCANDA scans at this stage
%pad TS with negative inverse
padStart = TSm(:,end:-1:2) * -1;
padEnd = TSm(:,end:-1:2) * -1;
padTSm = [padStart,TSm,padEnd];
%set up bp filter
TR = 2.2; %hard-coded for NCANDA sequence
keepFreq = [0.009 0.08];
Fsamp = 1/TR; %sampling frequency
ButtN = 6; %kept from 'BandPassfMRI.m'
Wn = keepFreq/(Fsamp/2);
[b, a] = butter(ButtN,Wn);
%apply bp filter
bppadTSm = nan(size(padTSm));
for i = 1 : height(padTSm) %apply bp to each voxel individually
    bppadTSm(i,:) = filtfilt(b, a, padTSm(i,:));
end  
bpTSm = bppadTSm(:,269:269+268); %remove padding
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %Plot TS for specified voxel (plotVox) before and after bp filtering
% f = figure; f.Position =[100 100 800 400]; hold on;
% plotVox = 10000;
% % plot(TS(plotVox,:),'k'); %post-hal, pre-networks
% plot(TSm(plotVox,:),'k'); %post-motion regression, pre-bp filter
% plot(bpTSm(plotVox,:),'r'); %post bp filter
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Mean Global, WM, CSF signal (& derivatives) regression %%%
fprintf([scanID ' | #### Tissue Regressions\n']);
%get csf signal (point_csf overlap with tpointer)
[~,~,idb] = intersect(point_csf,tpointer);
csfTS = bpTSm(idb,:); 
csfTS = mean(csfTS,1);
dcsfTS = [0,diff(csfTS)];
%get white matter signal (point_wm overlap with tpointer)
[~,~,idb] = intersect(point_wm,tpointer);
wmTS = bpTSm(idb,:); 
wmTS = mean(wmTS,1);
dwmTS = [0,diff(wmTS)];
%get signal within brain mask only (pointer overlap with tpointer)
[~,ida,idb] = intersect(pointer,tpointer);
pointer = pointer(ida); %adjust pointer in case any voxels from brain mask were removed
globalTS = bpTSm(idb,:); 
globalTS = mean(globalTS,1);
dglobalTS = [0,diff(globalTS)];
%combine tissue type TS into regressor array
tissueTS = [globalTS; wmTS; csfTS; dglobalTS; dwmTS; dcsfTS];
tissueTS = tissueTS';
writematrix(tissueTS,[NetDir 'TissueTS_unsmooth.txt'])
ctissue = tissueTS - ones(269,1)*(sum(tissueTS,1)/269); %hard-coding to 269, the number of volumes in NCANDA scans at this stage
%get brain mask ts
bpTSm = bpTSm(idb,:);
%Regress out MPar (code here is essentially the same as 'xnet_regression.m')
beta = pinv(ctissue) * bpTSm';
tbpTSm = bpTSm' - ctissue*beta;
tbpTSm = tbpTSm'; %tbpTSm is the residual time series (BOLD with global, WMavg, CSFavg signal regressed out)
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %Plot TS for specified voxel (plotVox) after each step
% f = figure; f.Position = [100 100 1600 800]; hold on;
% plotVox = 200;
% plot(TS(idb(plotVox),:),'k','LineWidth',3); %post-hal, pre-networks
% plot(TSm(idb(plotVox),:),'b'); %post-motion regression
% plot(bpTSm(plotVox,:),'g'); %post-bp filter
% plot(tbpTSm(ida(plotVox),:),'r','LineWidth',3); %post tissue regression
% legend({'Post-Hal','Motion','Band Pass','Tissues'},'Location','northeast');
% ylabel('Signal'); xlabel('Volume');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Save out useful stuff
save([NetDir '_ImgInfo_unsmooth.mat'],'pointer');
wfu_init_nd([NetDir 'TS_unsmooth.nd'],size(tbpTSm),'double');
wfu_write_nd([NetDir 'TS_unsmooth.nd'],tbpTSm, {1:size(tbpTSm,1), 1:size(tbpTSm,2)});
% BOLD = load_untouch_nii([funcImgBaseDir 'wcurtxREST.nii']);
% BOLD.img = zeros(size(BOLD.img));
% for tr = 1 : BOLD.hdr.dime.dim(5)
%     frame = zeros(size(BOLD.img,1),size(BOLD.img,2),size(BOLD.img,3));
%     frame(pointer) = tbpTSm(:,tr);
%     BOLD.img(:,:,:,tr) = frame;
% end
% save_untouch_nii(BOLD,[NetDir 'TS.nii']);
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Motion Scrubbing
fprintf([scanID ' | ##### Motion Scrubbing\n']);
%GET MOTION
Motion = MPar(:,7:12);
sumMotion = sum(abs(Motion),2);
motLocs = find(sumMotion > 0.5);
%GET DVARS
%Mode 1000 Normalization (to match Power)
meanshift = meanmeanTS * ones(length(pointer),269); %shift BOLD TS for each voxel by average pre-networks image intensity
scaledTS = normalize(tbpTSm,'center') + meanshift;
TSmodeNorm = scaledTS;
nbins = 1000;
for vol = 1 : width(TS)
    %make histogram (approximates mode value)
    [counts, edges] = histcounts(TSmodeNorm(:,vol), nbins);
    [~, idx] = max(counts);
    modeVal = (edges(idx) + edges(idx+1))/2;
    % Scale so mode = 1000
    scaleFactor = 1000 / modeVal;
    TSmodeNorm(:,vol) = TSmodeNorm(:,vol) * scaleFactor;
end
%calculate DVARS
dTS = diff(TSmodeNorm,1,2);
DVARS = sqrt(mean(dTS.^2,1));
sigLocs = find(DVARS>5);
%find volumes to scrub
matchLocs = intersect(motLocs,sigLocs);        
movedFlag = zeros(1,269);
movedFlag(matchLocs) = 1;
scrubFlag = zeros(1,269);
for vol = 1 : length(scrubFlag)
    if movedFlag(vol) == 1
        if length(scrubFlag)-vol>1
            scrubFlag(vol:vol+2) = 1;   %scrub current volume and 2 following (unless current volume is at end, then scrub to end of scan)
        elseif length(scrubFlag)-vol>0
            scrubFlag(vol:vol+1) = 1;
        else
            scrubFlag(vol) = 1;
        end 
        if vol>1
            scrubFlag(vol-1) = 1; %scrub preceding volume if the current volume is not volume 1
        end
    end    
end
scrubLocs = find(scrubFlag==1);
%scrub identified volumes
tbpTSm_ms = tbpTSm;
tbpTSm_ms(:,scrubFlag==1) = [];
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Save out useful stuff
wfu_init_nd([NetDir 'TS_MS_unsmooth.nd'],size(tbpTSm_ms),'double');
wfu_write_nd([NetDir 'TS_MS_unsmooth.nd'],tbpTSm, {1:size(tbpTSm_ms,1), 1:size(tbpTSm_ms,2)}); %save out ND file
% BOLD = load_untouch_nii([funcImgBaseDir 'wcurtxREST.nii']);
% BOLD.img = zeros(size(BOLD.img));
% if size(tbpTSm_ms,2) < size(BOLD.img,4)
% BOLD.img(:,:,:,size(tbpTSm_ms,2):size(BOLD.img,4)) = []; %resize time dimension of image to line up with scrubbed TS
% end
% BOLD.hdr.dime.dim(5) = size(tbpTSm_ms,2);
% for tr = 1 : BOLD.hdr.dime.dim(5)
%     frame = zeros(size(BOLD.img,1),size(BOLD.img,2),size(BOLD.img,3));
%     frame(pointer) = tbpTSm_ms(:,tr);
%     BOLD.img(:,:,:,tr) = frame;
% end
% save_untouch_nii(BOLD,[NetDir 'TS_MS.nii']); %save out nifti
save([NetDir '_ScrubInfo_unsmooth.mat'],'sumMotion','DVARS','motLocs','sigLocs','matchLocs','scrubLocs');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %Make useful motion/signal change visual
% f = figure; f.Position = [100 100 1500 400];
% subplot(4,1,1); hold on;
% plot([sumMotion],'r'); ylabel('FD (mm)'); ylim([0 4]);
% line([0 269], [0.5 0.5],'LineStyle','--','Color','k');
% title([subject ' | ' visit]); xlim([1 269]);
% subplot(4,1,2); hold on;
% plot([0 DVARS],'b'); ylabel('DVARS'); ylim([0 20]);
% line([0 269], [5 5],'LineStyle','--','Color','k');  xlim([1 269]);
% subplot(4,1,3);
% imagesc(TSmodeNorm); colormap gray; clim([975 1025]);
% subplot(4,1,4);
% forviewing = [movedFlag;scrubFlag];
% imagesc(forviewing); colormap gray;
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%%%%% %%%%%% %%%%%% Network Stuff - Nc Approach %%%%%% %%%%%% %%%%%%
% %%% Make Network
% fprintf([scanID ' | #####@ Generating Network (Nc)\n']);
% AijDir = [NetDir '/Aij_250_Nc/'];
% wfu_mkdir(AijDir);
% %run correlations
% corrMat = corr(tbpTSm_ms');
% %retain only positive edges
% corrMat(corrMat<0) = 0;
% %zero out diagonal
% corrMat(1:length(corrMat)+1:end) = 0;
% %S = ln(N) / ln(k)
% S = 2.5; %density threshold
% N = length(pointer); %voxels (nodes) in brain mask
% k = exp(log(N)/S); %average node degree
% K = round(k*N); %Number of edges to keep
% sortedCorrVals = sort(corrMat(:),'descend');
% cutoff = sortedCorrVals(K);
% Aij = corrMat;
% Aij(Aij>=cutoff) = 1;
% Aij(Aij<1) = 0;
% Aij = logical(Aij);
% save([AijDir 'Aij.mat'],'Aij');
% %Truncate to just keep giant component
% [Comp,CompSize] = get_components(Aij);
% Nc = max(CompSize);
% Nc_num = find(CompSize == max(CompSize));
% nodesInNc = find(Comp == Nc_num);
% trAij = Aij(nodesInNc,nodesInNc);
% trpointer = pointer(nodesInNc);
% save([AijDir 'trAij.mat'],'trAij');
% K = sum(sum(trAij))/2;
% % CC = clustering_coef_bu(trAij);
% % Eg = efficiency_bin(trAij);
% save([AijDir '_NetInfo.mat'],'Nc','K','trpointer');
% %%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% %%% Make Community Landscape
% fprintf([scanID ' | #####@@ Landscaping (Nc)\n']);
% %run Leiden algorithm
% system(['/isilon/datalake/lcbn_research/final/software/LCBN/miniconda3/bin/python leiden_wrapper.py ' AijDir 'trAij.mat' ' ' AijDir 'communities_leiden.csv']);
% %map communities to brain
% Landscape = brainMask;
% Landscape.img = zeros(size(Landscape.img));
% Mod = readtable([AijDir 'communities_leiden.csv']);
% for mod = 1 : height(Mod)
%     comNum = mod + 1;
%     voxIDstr = Mod.voxels{mod};
%     voxIDpy = str2num(strrep(voxIDstr,'''',''));
%     voxID = voxIDpy+1;
% 
%     Landscape.img(trpointer(voxID)) = comNum;
% end
% save_untouch_nii(Landscape,[AijDir '/Landscape.nii']); %save out landscape nifti
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

%%%%%% %%%%%% %%%%%% Network Stuff - MST Approach %%%%%% %%%%%% %%%%%%
%%% Make Network
fprintf([scanID ' | ##### & Generating Network (MST)\n']);
AijDir = [NetDir '/Aij_250_MST/'];
wfu_mkdir(AijDir);
%run correlations
corrMat = corr(tbpTSm_ms');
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
save([AijDir 'Aij_unsmooth.mat'],'Aij');
% CC = clustering_coef_bu(trAij);
% Eg = efficiency_bin(trAij);
K = sum(sum(Aij))/2;
Nc = length(pointer);
save([AijDir '_NetInfo_unsmooth.mat'],'Nc','K','pointer');
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%%% Make Community Landscape
fprintf([scanID ' | ##### && Landscaping (MST)\n']);
%run Leiden algorithm
system(['/isilon/datalake/lcbn_research/final/software/LCBN/miniconda3/bin/python leiden_wrapper_mst.py ' AijDir 'Aij_unsmooth.mat' ' ' AijDir 'communities_leiden_unsmooth.csv']);
%map communities to brain
Landscape = brainMask;
Landscape.img = zeros(size(Landscape.img));
opts = delimitedTextImportOptions('NumVariables',2);
opts.VariableNames = {'community','voxels'};
Mod = readtable([AijDir 'communities_leiden_unsmooth.csv'],opts);
for mod = 1 : height(Mod)
    comNum = mod + 1;
    voxIDstr = Mod.voxels{mod};
    voxIDpy = str2num(strrep(voxIDstr,'''',''));
    voxID = voxIDpy+1;

    Landscape.img(pointer(voxID)) = comNum;
end
save_untouch_nii(Landscape,[AijDir '/Landscape_unsmooth.nii']); %save out landscape nifti











