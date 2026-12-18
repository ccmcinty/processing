function networks_terminal_run(start,nScans)

data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
    'demographics_10y_hasRawImages_v3.csv']);
subs = data.subject;
visits = data.visit;

for scan = start:start+nScans %special subs = 1,2,9,2641,4594,4939 || 197

    %Basic Preprocessing
    try
        networks_voxel_MS_iso(subs{scan},visits{scan});
    catch
        diehal();
    end

end
