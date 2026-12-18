function ants_apply_coreg(RefFN,MoveFN,outFN,TranslateName,interpType,isInverse)

%check if moving image is 4d
temp = load_untouch_nii(MoveFN);
if temp.hdr.dime.dim(1) == 4
    name4d = '-e 3 ';
else
    name4d = '';
end

if interpType == 1
    interpolationName = 'Linear';
elseif interpType == 2
    interpolationName = 'NearestNeighbor';
end

if isInverse
    transformName = ['[' TranslateName ',' num2str(1) ']'];
else
    transformName = TranslateName;
end


systemCall = ['antsApplyTransforms -d 3 ' name4d ...
    '--input ' MoveFN ' ' ...
    '--reference-image ' RefFN ' ' ...
    '--output ' outFN ' ' ...
    '--transform ' transformName ' ' ...
    '--interpolation ' interpolationName];
system(systemCall);

end

