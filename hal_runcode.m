close all
clear all
clc
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% data = readtable(['/isilon/datalake/lcbn_research/final/NCANDA/nonimaging/' ...
%     'demographics_10y_hasRawImages_v3.csv']);
data = readtable('/isilon/datalake/lcbn_research/final/NCANDA/hal/analyses/Clayton/HSMM_w_covs/Aim2/sample.csv');
subs = data.NCANDA_ID;
visits = data(:,5:8);

%Individual Scan Preprocessing
% parpool(10);
for scan = 1
    %%%Basic Preprocessing
    % try
    tic
    % visit = visits.yr1;
    % hal4_smooth_longISO(subs{scan},visit{scan});
    visit = visits.yr2;
    hal4_smooth_longISO(subs{scan},visit{scan});
    % visit = visits.yr3;
    % hal4_smooth_longISO(subs{scan},visit{scan});
    % visit = visits.yr4;
    % hal4_smooth_longISO(subs{scan},visit{scan});
    toc
    % hal_cleanup_iso(subs{scan},visits{scan});

    % catch
    %     diehal();
    % end
end

% %Longitudinal Preprocessing
% Subs = unique(subs);
% for sub = 1 
%     % try
% 
%         hal4_long(Subs{sub});
% 
%     % end
% end
