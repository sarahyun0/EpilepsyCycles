%2025_윤서영
% spike counting
% input = table of metadata (including filepaths for spike timepoint txt
% files, recording druations, etc)
% (optional) seizuresS1 = table 
% output = Nx1 array 'spike_counts'
file_path = '';
data = readtable(file_path, 'Range','A1:J139','ReadVariableNames', true,  sheet='EpiRecordings');
%% 
fs = 200; % Sampling frequency (if needed)
interval = 5; % Unit of spike counting in seconds (same as sleep stage)
sz = true; 
id ="";                     % fixed

if isnumeric(data.recordingStart)
    data.recordingStart = datetime(data.recordingStart, "ConvertFrom", "excel");
end
data.ID = categorical(strtrim(string(data.ID)));   % clean IDs
disp(unique(data.ID))
filtered_rows = data(data.ID == id, :);
filtered_rows = filtered_rows(filtered_rows.EDF~="" , :);
count_array = filtered_rows.EDF;
recording_start = filtered_rows.recordingStart;
recording_end = filtered_rows.recordingEnd;
injection_date = mean(filtered_rows.injection);
start_date = dateshift(recording_start(1), 'start', 'day');
end_date = dateshift(recording_end(length(recording_start)),   'start', 'day');
day0 = (recording_start(1));
dayOne = day(recording_start(1));
ndays = days(end_date-start_date + 1);
spike_series = zeros(ndays, 3600*6/interval);

%% if seizures occurred, exclude ictal periods from counting
if sz
    sz_path = '';
    seizuresS1 = readtable(sz_path,'Range','A1:G371','ReadVariableNames', true);

     if isnumeric(seizuresS1.stTime)
        seizuresS1.stTime = datetime(seizuresS1.stTime, "ConvertFrom", "excel");
     end
    
    seizuresS1.ID = categorical(seizuresS1.ID);
    sz_rows = seizuresS1(seizuresS1.ID == id, :);
    sz_date = datetime(sz_rows.dateOfSz);
    sz_time = sz_rows.stTime;  % Array of 'st time'
    sz_duration = sz_rows.duration_s_;
    recTime = datetime(sz_rows.recTime);

    sz_time = dateshift(sz_date, 'start', 'day') + timeofday(sz_time);
end

%% 
for r = 1:size(count_array, 1)
    disp(count_array{r});
    spike_time = readmatrix(count_array{r});
    start = recording_start(r);
    end_ = recording_end(r);
    spike_rel = seconds(spike_time);
    hor = hours(spike_rel);
    
    spike_abs = spike_rel + start; %전체 레코딩 시작 시점 기준
    disp(spike_abs(spike_abs>end_))
    spike_abs = spike_abs(spike_abs<end_);
    disp('again')
    disp(spike_abs(spike_abs>end_))
    disp(spike_abs(length(spike_abs)-1))

    day_idx = days(dateshift(spike_abs, 'start', 'day') - dateshift(day0,'start','day')) + 1;
    time_idx = seconds(timeofday(spike_abs));   % seconds of day
    time_idx = time_idx - 10*3600;
    time_idx = time_idx((time_idx>0)&(time_idx<6*3600));

    bin_idx = floor(time_idx / interval) + 1;
    bin_idx(bin_idx > 86400/interval) = 86400/interval; % 엣지 보호

    day_idx = day_idx(day_idx<(ndays+1));
    bin_idx= bin_idx(day_idx<(ndays+1));
    A = accumarray([day_idx(:), bin_idx(:)], 1, [ndays, floor(86400/interval)]);
    spike_series = spike_series + A;
    
    if sz
        sz_day_idx = days(dateshift(sz_time, 'start', 'day') - dateshift(day0,'start','day')) + 1;
        sz_time_idx = seconds(timeofday(sz_time));
        sz_bin_start = floor(sz_time_idx / interval) + 1;                 % 시작 bin
        sz_bin_end   = floor((sz_time_idx + sz_duration) / interval) + 1;   % 끝 bin
        sz_bins_cell = arrayfun(@(s,e) (s:e).', ...
                            sz_bin_start, sz_bin_end, ...
                            'UniformOutput', false);
        sz_bin_idx_all = vertcat(sz_bins_cell{:});
        sz_days_cell = arrayfun(@(d,s,e) repmat(d, e-s+1, 1), ...
                                sz_day_idx, sz_bin_start, sz_bin_end, ...
                                'UniformOutput', false);
        sz_day_idx_all = vertcat(sz_days_cell{:});
        B = accumarray([sz_day_idx_all(:), sz_bin_idx_all(:)], 1, [ndays, floor(86400/interval)]);
        spike_series = spike_series-B;
    end
end

for d = 1:(ndays)
   date = days(start_date-injection_date)+ (d-1);
   spike = spike_series(d,:);
   %figure;
   plot(spike);
   xlabel('Time (min)');
   ylabel('Spike Count');
end


