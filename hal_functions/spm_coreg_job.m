function matlabbatch = spm_coreg_job(refFN,inFN)

inNii = load_untouch_nii(inFN);
nVols = inNii.hdr.dime.dim(5);
sourceList = '';
for i = 1 : nVols
    sourceList{i,1} = [inFN ',' num2str(i)];
end

matlabbatch{1}.spm.spatial.coreg.estimate.ref = {[refFN ',1']};
matlabbatch{1}.spm.spatial.coreg.estimate.source = {[inFN ',1']};
matlabbatch{1}.spm.spatial.coreg.estimate.other = sourceList;
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.cost_fun = 'nmi';
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.sep = [4 2];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.tol = [0.02 0.02 0.02 0.001 0.001 0.001 0.01 0.01 0.01 0.001 0.001 0.001];
matlabbatch{1}.spm.spatial.coreg.estimate.eoptions.fwhm = [7 7];
