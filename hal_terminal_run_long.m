function hal_terminal_run_long(start,nScans)

data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
    'demographics_10y_hasRawImages_v3.csv']);
% data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
%     'demographics_10y_hasRawImages_v3_baselineOnly.csv']);
subs = data.subject;
Subs = unique(subs);

for scan = start:start+nScans %special subs = 1,2,9,2641,4594,4939 || 197

    %Basic Preprocessing
    try
        hal4_long(Subs{scan});
    catch
        diehal();
    end
   
end
