%2025_윤서영
% wavelet transform for multidien rhythms

id ='';
spike_path = '');
load(spike_path); % load a variable named spike_counts

figure;
plot(spike_counts);

total_days = length(spike_counts)/24;
%% wavelet transform

% Morlet scales
C = 1;  
period_bins = [ ...
    2.4:1.2:31.2, ...      % 2.4 to 31.2 h (1.2 h spacing)
    33.6:2.4:48, ...       % 33.6 to 48 h (2.4 h spacing)
    52.8:4.8:96, ...       % 2.2 to 4 days (4.8 h spacing)
    108:12:240, ...        % 4.5 to 10 days (12 h spacing)
    264:16:476 ...         % 11 to 18 days (16 h spacing)
];
scales = ceil(period_bins./C);
%fprintf('Scales used: '); disp(scales);

% wavelet transform
try
    % cwt with Morlet ('morl')
    [coefficients, ~] = cwt(spike_counts, period_bins, 'morl', 'SamplingPeriod', 1); % 1 sample per bin; change if needed
    % power (magnitude) of the coefficients
    power_coefficients = abs(coefficients);
    
catch
    % cwtft with Morlet ('morl')
    % cwtft returns struct. 
    S = {spike_counts, 1};  % 1 sample per bin (= hourly); change if needed
    WT = cwtft(S, 'scales', scales, 'wavelet', 'morl');
    
    % power (magnitude) of the coefficients, coefficients are in WT.cfs (rows = scales, cols = time)
    coefficients = WT.cfs;
    power_coefficients = abs(coefficients);
end


%% plot coeff/periodograms
scale_power = sum(power_coefficients, 2);
[peaks, locs] = findpeaks(scale_power);
period = period_bins/24;
power = scale_power.^5;

figure;
plot(period, power);
findpeaks(scale_power)
disp(period_bins(locs)/24)

wt_results = [period_bins/24; scale_power'];

peak = locs(length(locs));
disp(period_bins(locs)/24)

mean_phase_spike = circ_mean(theta(:), spike_counts);
r_spike = circ_r(theta(:), spike_counts, 2*pi/24);
