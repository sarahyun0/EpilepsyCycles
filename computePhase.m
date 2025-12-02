%2025_윤서영
% compute phase for spikes and seizures at periodicity T

id = '';
T = 2.5 * 24;
sz = true;
%% spike data
% load data & normalize
spike_path = '';
load(spike_path); % load a variable named spike_counts
total_days = length(spike_counts)/24;
spike_counts=spike_counts(:);

% plot
figure;
plot(spike_counts)

% instantaneous phase extraction
theta = instant(T, spike_counts); % hours -> rad, T = cycle length in hours

% circStat (mean, resultant vector length & tests)
p_spike_o = circ_otest(theta, 1, spike_counts);
p_spike_r = circ_rtest(theta, spike_counts);
mean_phase_spike = circ_mean(theta(:), spike_counts);
r_spike = circ_r(theta(:), spike_counts);

%% seizure data
% load seizure data
sz_path = '';
seizuresS1 = readtable(sz_path,'Range','A1:G371','ReadVariableNames', true);

if sz
    if isnumeric(seizuresS1.stTime)
        seizuresS1.stTime = datetime(seizuresS1.stTime, "ConvertFrom", "excel");
    end
    seizuresS1.ID = categorical(seizuresS1.ID);
    id = sprintf('%s', num);
    filtered_rows = seizuresS1(seizuresS1.ID == id, :);
    
    date_array = datetime(filtered_rows.dateOfSz);
    days_array = filtered_rows.dayOfSz; % Array of 'day of sz'
    times_array = filtered_rows.stTime;  % Array of 'st time'
    dur_array = filtered_rows.duration_s_;
    recTime = datetime(filtered_rows.recTime);
    times_array = dateshift(date_array, 'start', 'day') + timeofday(times_array);
    times_rel = times_array-recTime;
    timepoints = hours(times_rel);
    timepoints = ceil(timepoints);
    valid_idx = (timepoints > 0)&(timepoints<length(spike_counts)+1);
    
    % timepoint(hours) -> rad
    seizure_theta = theta(round(timepoints(valid_idx))); %mod((2 * pi * timepoints(valid_idx)) / T, 2 * pi);

    % circStat (mean, resultant vector length & tests)
    p_o = circ_otest(seizure_theta);
    p_r = circ_rtest(seizure_theta);
    mean_phase_sz = circ_mean(seizure_theta);
    r_sz = circ_r(seizure_theta);
end

%% Phase shifts
% 'spike_counts' = (n*24, 1) array, n days
% 'sz_times' = (n*24, 1) array, n days

% compute phase shift
phase_shift = pi - mean_phase_spike; % shift
shifted_theta = mod(theta + phase_shift, 2*pi); % shifted

% binning
num_bins = 24;
edges = linspace(0, 2*pi, num_bins + 1);
bin_idx = discretize(shifted_theta, edges); 
weighted_counts = accumarray(bin_idx(bin_idx > 0)', spike_counts(bin_idx > 0)', [num_bins, 1]);

% same for seizure thetas
if sz_occurrence
    shifted_seizure_theta = mod(seizure_theta + phase_shift, 2*pi);
    bin_idx_sz = discretize(shifted_seizure_theta, edges); 
    shifted_mean_phase_sz = mod(mean_phase_sz + phase_shift, 2*pi); % apply shift afterward
end


%% functions
function inst_phase = instant(T, concatenated_spike_counts)
    peak_period_hr = T;  % T = cycle length in hours
    band_range = 0.333 * peak_period_hr;
    min_period_hr = peak_period_hr - band_range;
    max_period_hr = peak_period_hr + band_range;
    % --- Convert to frequency in Hz ---
    min_freq = 1 / (max_period_hr * 3600);  % in Hz
    max_freq = 1 / (min_period_hr * 3600);
    
    % --- Signal and sampling frequency ---
    Fs = 1 / 3600;  % e.g., sampling every 1 hour
    % --- Run wavelet transform ---
    [wt, freq] = cwt(concatenated_spike_counts, 'amor', Fs);  % wt is [freq x time]
    % --- Identify frequency band indices ---
    band_idx = find(freq >= min_freq & freq <= max_freq);
    
    % --- Extract phase and power ---
    band_coefs = wt(band_idx, :);  % Complex values
    band_phase = angle(band_coefs);  % Phase at each scale and time
    band_power = abs(band_coefs).^2;
    
    % --- For each time point, choose phase at scale with max power ---
    [~, max_idx] = max(band_power, [], 1);  % index of max power within band, for each time
    inst_phase = zeros(1, size(band_coefs, 2));
    for t = 1:length(inst_phase)
        inst_phase(t) = band_phase(max_idx(t), t);  % phase from max-power scale
    end
end
