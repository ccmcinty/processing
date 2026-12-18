function hal_terminal_run(start,nScans)

% data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
%     'demographics_10y_hasRawImages_v3.csv']);
% % data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
% %     'demographics_10y_hasRawImages_v3_baselineOnly.csv']);
% subs = data.subject;
% visits = data.visit;

data = readtable('/isilon/datalake/lcbn_research/final/NCANDA/hal/analyses/Clayton/HSMM_w_covs/Aim2/sample.csv');
subs = data.NCANDA_ID;
visits = data(:,5:8);

for scan = start:start+nScans %special subs = 1,2,9,2641,4594,4939 || 197

    % %Basic Preprocessing
    try
        visit = visits.yr1;
        hal4_smooth_longISO(subs{scan},visit{scan});
        visit = visits.yr2;
        hal4_smooth_longISO(subs{scan},visit{scan});
        visit = visits.yr3;
        hal4_smooth_longISO(subs{scan},visit{scan});
        visit = visits.yr4;
        hal4_smooth_longISO(subs{scan},visit{scan});
    catch
        diehal();
    end
    % try
    % 
    %     badFile_cleanup_iso(subs{scan},visits{scan});
    % 
    % end

end
