function matlabbatch = spm_smooth8_job(inFN,kernel)

inNii = load_untouch_nii(inFN);
nVols = inNii.hdr.dime.dim(5);
sourceList = '';
for i = 1 : nVols
    sourceList{i,1} = [inFN ',' num2str(i)];
end

matlabbatch{1}.spm.spatial.smooth.data = sourceList;
matlabbatch{1}.spm.spatial.smooth.fwhm = kernel;
matlabbatch{1}.spm.spatial.smooth.dtype = 0;
matlabbatch{1}.spm.spatial.smooth.im = 0;
matlabbatch{1}.spm.spatial.smooth.prefix = 's8';
