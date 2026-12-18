function matlabbatch = apply_vdm_job(boldFN,vdmFN)

inNii = load_untouch_nii(boldFN);
nVols = inNii.hdr.dime.dim(5);
sourceList = '';
for i = 1 : nVols
    sourceList{i,1} = [boldFN ',' num2str(i)];
end

matlabbatch{1}.spm.tools.fieldmap.applyvdm.data.scans = {sourceList};
matlabbatch{1}.spm.tools.fieldmap.applyvdm.data.vdmfile(1) = {[vdmFN ',1']};
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.pedir = 2;
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.which = [2 1];
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.rinterp = 4;
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.wrap = [0 0 0];
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.mask = 1;
matlabbatch{1}.spm.tools.fieldmap.applyvdm.roptions.prefix = 'u';

end