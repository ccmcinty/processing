function matlabbatch = spm_reslice_job(sourceFN,refFN)

%get number of volumes in image
sourceNii = load_untouch_nii(sourceFN);
nVols = sourceNii.hdr.dime.dim(5);

%make source img list (specify volumes needing reslicing)
sourceList = '';
for i = 1 : nVols
    sourceList{i} = [sourceFN ',' num2str(i)];
end

matlabbatch{1}.spm.spatial.coreg.write.ref = {[refFN ',1']}; %REF IMG
matlabbatch{1}.spm.spatial.coreg.write.source = sourceList'; %SOURCE IMG
matlabbatch{1}.spm.spatial.coreg.write.roptions.interp = 0;
matlabbatch{1}.spm.spatial.coreg.write.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.spatial.coreg.write.roptions.mask = 0;
matlabbatch{1}.spm.spatial.coreg.write.roptions.prefix = 'r';

end

