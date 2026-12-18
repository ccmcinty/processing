function matlabbatch = spm_slicetime_job(inFN,nSlices,tr,ta,so,refSlice,prefix)

inNii = load_untouch_nii(inFN);
nVols = inNii.hdr.dime.dim(5);
sourceList = '';
for i = 1 : nVols
    sourceList{i,1} = [inFN ',' num2str(i)];
end

matlabbatch{1}.spm.temporal.st.scans = {sourceList};
matlabbatch{1}.spm.temporal.st.nslices = nSlices;
matlabbatch{1}.spm.temporal.st.tr = tr;
matlabbatch{1}.spm.temporal.st.ta = ta;
matlabbatch{1}.spm.temporal.st.so = so;
matlabbatch{1}.spm.temporal.st.refslice = refSlice;
matlabbatch{1}.spm.temporal.st.prefix = prefix;

end