function [mt_spectrogram,stimes,sfreqs] = multitaper_spectrogram(varargin)
%MULTITAPER_SPECTROGRAM  Compute the multitaper spectrogram for time series data
%
%   Usage:
%       [spect,stimes,sfreqs] = multitaper_spectrogram(data, Fs, frequency_range, taper_params, window_params, NFFT_val, detrend_opt, weighting, plot_on, verbose, xyflip)
%       [spect,stimes,sfreqs] = multitaper_spectrogram(data, Fs, 'Name', Value, ...)
%
%   Input:
%       data: <number of samples> x 1 vector - time series data -- required
%       Fs: double - sampling frequency in Hz -- required
%
%       (Can be positional or name-value pair arguments)
%       frequency_range: 1x2 vector - [<min frequency>, <max frequency>] (default: [0 nyquist])
%       taper_params: 1x2 vector - [<time-halfbandwidth product>, <number of tapers>] (default: [5 9])
%       window_params: 1x2 vector - [window size (seconds), step size (seconds)] (default: [5 1])
%       NFFT_val: double - minimum FFT length; the FFT uses max(2^nextpow2(<window samples>),
%                 2^nextpow2(NFFT_val)), so larger values add zero padding for interpolation (default: 0)
%       detrend_opt: string - detrend data window ('linear' (default), 'constant', 'off')
%       weighting: string - weighting of tapers ('unity' (default), 'eigen', 'adapt')
%       plot_on: boolean to plot results (default: true)
%       verbose: boolean to display spectrogram properties (default: true)
%       xyflip: boolean - return the spectrogram as TxF instead of FxT (default: false)
%
%       (Name-value only)
%       tapers: <window samples> x <number of tapers> matrix - precomputed DPSS tapers, e.g. from
%               dpss(<window samples>, TW, K). Skips taper computation so tapers can be reused across
%               calls; the number of tapers comes from the matrix (taper_params is only used for display).
%       taper_eigenvalues: <number of tapers> x 1 vector - eigenvalues of the supplied tapers (second
%               output of dpss). Required only for 'eigen' or 'adapt' weighting.
%
%   Output:
%       spect: FxT matrix of spectral power
%       stimes: 1xT vector of times for the center of the spectral bins
%       sfreqs: 1xF vector of frequency bins for the spectrogram
%
%   Example:
%   In this example we create some chirp data and run the multitaper spectrogram on it.
%       Fs=200; %Sampling Frequency
%       frequency_range=[0 25]; %Limit frequencies from 0 to 25 Hz
%       taper_params=[3 5]; %Time bandwidth and number of tapers
%       window_params=[4 1]; %Window size is 4s with step size of 1s
%       nfft=[]; %Use default
%       detrend_opt='constant' %detrend each window by subtracting the average
%       weighting='unity' %weight each taper at 1
%       plot_on=true; %plot spectrogram
%       verbose=true; %print extra info
%
%       %Generate sample chirp data
%       t=1/Fs:1/Fs:600; %Create 10 minutes of data
%       f_start=1;f_end=20; % Set chirp range in Hz
%       data=chirp(t,f_start,t(end),f_end,'logarithmic');
%
%       %Compute the multitaper spectrogram
%       [spect,stimes,sfreqs] = multitaper_spectrogram(data, Fs,frequency_range, taper_params, window_params, nfft, detrend_opt, weighting, plot_on, verbose);
%
%       %Example of name-value pair call
%       [spect,stimes,sfreqs] = multitaper_spectrogram(data, Fs,'nfft', nfft, 'plot_on', true);
%
%   This code is companion to the paper:
%         "Sleep Neurophysiological Dynamics Through the Lens of Multitaper Spectral Analysis"
%         Michael J. Prerau, Ritchie E. Brown, Matt T. Bianchi, Jeffrey M. Ellenbogen, Patrick L. Purdon
%         December 7, 2016 : 60-92
%         DOI: 10.1152/physiol.00062.2015
%   which should be cited for academic use of this code.
%
%   A full tutorial on the multitaper spectrogram can be found at:
%   http://www.sleepEEG.org/multitaper
%
%   Copyright 2024 Michael J. Prerau Laboratory. - http://www.sleepEEG.org
%   Authors: Michael J. Prerau, Ph.D., Mingjian He, Ph.D.
% ********************************************************************

%% PROCESS DATA AND PARAMETERS
%Process user input
[data, Fs, frequency_range, time_bandwidth, num_tapers, winsize_samples, winstep_samples, window_start, num_windows, nfft, detrend_opt, weighting, plot_on, verbose, xyflip, DPSS_tapers, DPSS_eigen] = process_input(varargin{:});

%Set up and display spectrogram parameters
[window_idxs, stimes, sfreqs, freq_inds] = get_windows(Fs, nfft, frequency_range, window_start, winsize_samples);

if verbose
    display_spectrogram_props([time_bandwidth num_tapers], [winsize_samples winstep_samples], frequency_range, detrend_opt, Fs, nfft);
end

%Preallocate spectrogram and slice data for efficient parallel computing
data_type = class(data);
mt_spectrogram = zeros(sum(freq_inds), num_windows, data_type);
data_segments = data(window_idxs)';

%Start timing
start_time = datetime('now');

%% COMPUTE THE MULTITAPER SPECTROGRAM
%
%     STEP 1: Compute DPSS tapers based on desired spectral properties
%     STEP 2: Multiply the data segment by the DPSS Tapers
%     STEP 3: Compute the spectrum for each tapered segment
%     STEP 4: Take the mean of the tapered spectra

%Generate DPSS tapers (STEP 1), unless precomputed tapers were supplied
if isempty(DPSS_tapers)
    [DPSS_tapers, DPSS_eigen] = dpss(winsize_samples, time_bandwidth, num_tapers);
end

% pre-compute weights
if weighting == 1
    wt = DPSS_eigen / num_tapers;
elseif weighting == 0
    wt = ones(num_tapers,1) / num_tapers;
else
    wt = 0;
end

if num_windows == 1
    data_segments = data_segments(:);
end

%Loop in parallel over all of the windows
parfor n = 1:num_windows
    %Grab the data for the given window
    data_segment = data_segments(:,n);

    %Skip empty segments
    if all(data_segment == 0)
        continue;
    end

    if any(isnan(data_segment))
        mt_spectrogram(:,n) = nan;
        continue;
    end

    %Option to detrend_opt data to remove low frequency DC component
    if detrend_opt
        data_segment = detrend(data_segment, detrend_opt - 1); % 2->1 for 'linear', 1->0 for 'constant'
    end

    %Multiply the data by the tapers (STEP 2)
    tapered_data = repmat(data_segment,1,num_tapers) .* DPSS_tapers;

    %Compute the FFT (STEP 3)
    fft_data = fft(tapered_data, nfft);

    %Compute the weighted mean spectral power across tapers (STEP 4)
    Spower = imag(fft_data).^2 + real(fft_data).^2;
    if weighting == 2
        % adaptive weights - for colored noise spectrum (Percival & Walden p368-p370)
        x = data_segment;
        Tpower = x'*x/length(x);
        Spower_iter = mean(Spower(:,1:2),2);
        a = (1-DPSS_eigen)*Tpower;
        for ii = 1:3 % run 3 iterations
            % calculate the MSE weights
            b=(Spower_iter*ones(1,num_tapers))./(Spower_iter*DPSS_eigen'+ones(nfft,1)*a');
            % calculate new spectral estimate
            wk=(b.^2).*(ones(nfft,1)*DPSS_eigen');
            Spower_iter=sum(wk'.*Spower')' ./ sum(wk,2);
        end
        mt_spectrum = Spower_iter;
    else
        % eigenvalue or uniform weights
        mt_spectrum = Spower * wt;
    end

    %Add the spectrum to the spectrogram
    mt_spectrogram(:,n) = mt_spectrum(freq_inds);
end


%Compute one-sided PSD spectrum
DC_select = find(sfreqs==0);
Nyquist_select = find(sfreqs==Fs/2);
select = setdiff(1:length(sfreqs), [DC_select, Nyquist_select]);
mt_spectrogram = [mt_spectrogram(DC_select,:); 2*mt_spectrogram(select,:); mt_spectrogram(Nyquist_select,:)] / Fs;

%Flip if requested
if xyflip; mt_spectrogram = mt_spectrogram'; end


%% PLOT THE SPECTROGRAM

%Show timing if verbose
if verbose
    disp(' ');
    disp(['Estimation time: ' char(datetime('now') - start_time)]);
end

%Plot the spectrogram
if plot_on
    if xyflip
        imagesc(stimes, sfreqs, nanpow2db(mt_spectrogram'));
    else
        imagesc(stimes, sfreqs, nanpow2db(mt_spectrogram));
    end
    axis xy

    xlabel('Time (s)');
    ylabel('Frequency (Hz)');

    climscale;
    c = colorbar_noresize;
    ylabel(c,'Power (dB)');

    axis tight
end

end


% ********************************************
%           HELPER FUNCTIONS
% ********************************************
%% PROCESS THE USER INPUT

function [data, Fs, frequency_range, time_bandwidth, num_tapers, winsize_samples, winstep_samples,...
    window_start, num_windows, nfft, detrend_opt, weighting, plot_on, verbose, xyflip, DPSS_tapers, DPSS_eigen] = process_input(data, Fs, varargin)

% Parse inputs
p = inputParser;
p.addRequired('data', @(x) validateattributes(x, {'numeric'}, {'real','vector'}));
p.addRequired('Fs', @(x) validateattributes(x, {'numeric'}, {'real','finite','positive','scalar'}));

% Default values
default_frequency_range = [0 Fs/2];
default_taper_params = [5 9];
default_window_params = [5 1];
default_NFFT_val = 0;
default_detrend_opt = 'linear';
default_weighting = 'unity';
default_plot_on = true;
default_verbose = true;
default_xyflip = false;

% Optional inputs
p.addOptional('frequency_range', default_frequency_range, @(x) isempty(x) || (isnumeric(x) && isvector(x) && numel(x) == 2));
p.addOptional('taper_params', default_taper_params, @(x) isempty(x) || (isnumeric(x) && isvector(x) && numel(x) == 2));
p.addOptional('window_params', default_window_params, @(x) isempty(x) || (isnumeric(x) && isvector(x) && numel(x) == 2));
p.addOptional('NFFT_val', default_NFFT_val, @(x) isempty(x) || (isnumeric(x) && isscalar(x) && x >= 0 && mod(x, 1) == 0));
p.addOptional('detrend_opt', default_detrend_opt, @(x) isempty(x) || any(validatestring(lower(x), {'linear', 'constant', 'off'})));
p.addOptional('weighting', default_weighting, @(x) isempty(x) || any(validatestring(lower(x), {'unity', 'eigen', 'adapt'})));
p.addOptional('plot_on', default_plot_on, @(x) isempty(x) || (islogical(x) && isscalar(x)));
p.addOptional('verbose', default_verbose, @(x) isempty(x) || (islogical(x) && isscalar(x)));
p.addOptional('xyflip', default_xyflip, @(x) isempty(x) || (islogical(x) && isscalar(x)));

% Precomputed tapers (name-value only). 'taper_eigenvalues' is deliberately not named 'eigenvalues':
% inputParser would read the existing positional weighting value 'eigen' as that parameter's name.
p.addParameter('tapers', [], @(x) validateattributes(x, {'numeric'}, {'2d', 'real', 'nonempty'}));
p.addParameter('taper_eigenvalues', [], @(x) validateattributes(x, {'numeric'}, {'vector', 'real', 'nonempty'}));

parse(p, data, Fs, varargin{:});

% Access parsed values
data = p.Results.data;
Fs = p.Results.Fs;

% Replace empty values with default values
if isempty(p.Results.frequency_range)
    frequency_range = default_frequency_range;
else
    frequency_range = p.Results.frequency_range;
end

if isempty(p.Results.taper_params)
    taper_params = default_taper_params;
else
    taper_params = p.Results.taper_params;
end

if isempty(p.Results.window_params)
    data_window_params = default_window_params;
else
    data_window_params = p.Results.window_params;
end

if isempty(p.Results.NFFT_val)
    NFFT_val = default_NFFT_val;
else
    NFFT_val = p.Results.NFFT_val;
end

if isempty(p.Results.detrend_opt)
    detrend_opt = 'linear';
else
    detrend_opt = p.Results.detrend_opt;
end

if isempty(p.Results.weighting)
    weighting = 'unity';
else
    weighting = p.Results.weighting;
end

if isempty(p.Results.plot_on)
    plot_on = true;
else
    plot_on = p.Results.plot_on;
end

if isempty(p.Results.verbose)
    verbose = true;
else
    verbose = p.Results.verbose;
end

if isempty(p.Results.xyflip)
    xyflip = false;
else
    xyflip = p.Results.xyflip;
end

%Set either linear or constant detrending
switch lower(detrend_opt)
    case 'linear'
        detrend_opt = 2;
    case 'constant'
        detrend_opt = 1;
    case 'off'
        detrend_opt = 0;
end

%Set taper weighting options
switch lower(weighting)
    case 'adapt'
        weighting = 2;
    case 'eigen'
        weighting = 1;
    case 'unity'
        weighting = 0;
end

%Fix error in frequency range
%Set max frequency to nyquist if only lower bound specified
if isscalar(frequency_range)
    frequency_range(2) = Fs/2;
elseif frequency_range(2) > Fs/2
    frequency_range(2) = Fs/2;
    warning(['Upper frequency range greater than Nyquist, setting range to [' num2str(frequency_range(1)) ' ' num2str(frequency_range(2)) ']']);
end

%Set the number of tapers if none supplied
time_bandwidth = taper_params(1);
assert(time_bandwidth>0,'TW must be positive');

%Set the number of tapers to 2 x floor(TW)-1 if none supplied
if isscalar(taper_params)
    num_tapers = floor(2*(time_bandwidth))-1;
    warning(['No taper number specified, setting number of tapers to ' num2str(num_tapers)]);
else
    num_tapers = taper_params(2);
end

%Throw warning for tapers
if num_tapers ~= floor(2*time_bandwidth(1) - 1)
    warning(['Number of tapers is optimal at floor(2*TW - 1). Consider using [' num2str(taper_params(1)) ' ' num2str(floor(2*taper_params(1) - 1)) ']']);
end

%Compute the data window and step size in samples
if mod(data_window_params(1)*Fs,1)
    winsize_samples=round(data_window_params(1)*Fs);
    if mod(data_window_params(1)*Fs,1)>1e-10 %Do not output error if precision issue
        warning(['Window size is not clearly divisible by sampling frequency. Adjusting window size to ' num2str(winsize_samples/Fs) ' seconds']);
    end
else
    winsize_samples=data_window_params(1)*Fs;
end

assert(winsize_samples<=length(data),['Window size is ' num2str(winsize_samples) ' samples but data is only ' num2str(length(data)) ' samples'])
assert(winsize_samples>0, 'Window size must be positive');

%Use precomputed tapers if supplied. The number of tapers then comes from the taper matrix,
%and taper_params is only used for the displayed properties.
DPSS_tapers = p.Results.tapers;
DPSS_eigen = p.Results.taper_eigenvalues;
if ~isempty(DPSS_tapers)
    assert(size(DPSS_tapers, 1) == winsize_samples, ...
        'Supplied tapers have %d samples but the window is %d samples', size(DPSS_tapers, 1), winsize_samples);
    DPSS_tapers = double(DPSS_tapers);
    num_tapers = size(DPSS_tapers, 2);

    if isempty(DPSS_eigen)
        assert(weighting == 0, 'taper_eigenvalues must be supplied with tapers for ''eigen'' or ''adapt'' weighting');
        %Placeholder only: unity weighting does not use the eigenvalues
        DPSS_eigen = ones(num_tapers, 1);
    else
        assert(numel(DPSS_eigen) == num_tapers, ...
            'Got %d taper_eigenvalues for %d supplied tapers; the counts must match', numel(DPSS_eigen), num_tapers);
        DPSS_eigen = double(DPSS_eigen(:));
    end
end

if mod(data_window_params(2)*Fs,1)
    winstep_samples=round(data_window_params(2)*Fs);
    if mod(data_window_params(2)*Fs,1)>1e-10 %Do not output error if precision issue
        warning(['Window step size is not clearly divisible by sampling frequency. Adjusting window size to ' num2str(winstep_samples/Fs) ' seconds']);
    end
else
    winstep_samples=data_window_params(2)*Fs;
end

assert(winstep_samples>0, 'Window step must be positive');

%Total data length
N=length(data);

%Force data to be a column vector
if isrow(data)
    data = data(:);
end

%Window start indices
window_start = 1:winstep_samples:N-winsize_samples+1;
%Number of windows
num_windows = length(window_start);

%Number of points in the FFT: at least the window length rounded up to a power of 2, so the data
%are never truncated; a larger NFFT_val adds zero padding. This matches the compiled mex
%(multitaper_spectrogram_coder). NFFT_val = 0 gives 2^nextpow2(0) = 1, i.e. the window-based default.
nfft = max(2^nextpow2(winsize_samples), 2^nextpow2(NFFT_val));
end

%% PROCESS THE SPECTROGRAM PARAMETERS

function [window_idxs, stimes, sfreqs, freq_inds] = get_windows(Fs, nfft, frequency_range, window_start, datawin_size)
%Create the frequency vector
df = Fs/nfft;
sfreqs = 0:df:Fs-df; % all possible frequencies

%Get just the frequencies for the given frequency range
freq_inds = (sfreqs >= frequency_range(1)) & (sfreqs <= frequency_range(2));
sfreqs = sfreqs(freq_inds);

%Compute the times of the middle of each spectrum
window_middle_samples = window_start + round(datawin_size/2);
stimes = (window_middle_samples-1)/Fs; % stimes start from 0

%Data windows
window_idxs = window_start' + (0:datawin_size-1);
end

%% DISPLAY SPECTROGRAM PROPERTIES

function display_spectrogram_props(taper_params, data_window_params, frequency_range, detrend_opt, Fs, NFFT)
data_window_params = data_window_params/Fs;
%my_pool = gcp;
switch detrend_opt
    case 2
        det_string = 'Linear';
    case 1
        det_string = 'Constant';
    case 0
        det_string = 'Off';
end

% Display spectrogram properties
disp(' ');
disp('Multitaper Spectrogram Properties:');
disp(' ');
disp(['    Spectral Resolution: ' num2str((2*taper_params(1))/data_window_params(1)) 'Hz']);
disp(['    Window Length: ' num2str(data_window_params(1)) 's']);
disp(['    Window Step: ' num2str(data_window_params(2)) 's']);
disp(['    Time Half-Bandwidth Product: ' num2str(taper_params(1))]);
disp(['    Number of Tapers: ' num2str(taper_params(2))]);
disp(['    Frequency Range: ' num2str(frequency_range(1)) 'Hz - ' num2str(frequency_range(2)) 'Hz']);
disp(['    Frequency Bin Size: ' num2str(Fs/NFFT) 'Hz']);
disp(['    Detrending: ' det_string]);
disp(' ');
end

%% POW2DB FOR NAN ENTRIES

function ydB = nanpow2db(y)
%POW2DB   Power to dB conversion, setting all bad values to nan
%   YDB = POW2DB(Y) convert the data Y into its corresponding dB value YDB
%
%   % Example:
%   %   Calculate ratio of 2000W to 2W in decibels
%
%   y1 = pow2db(2000/2)     % Answer in db

%   Copyright 2006-2014 The MathWorks, Inc.
% EDITED BY MJP 2/7/2020

% #codegenr
% cond = all(y(:)>=0);
% if ~cond
%     coder.internal.assert(cond,'signal:pow2db:InvalidInput');
% end

%ydB = 10*log10(y);
%ydB = db(y,'power');
% We want to guarantee that the result is an integer
% if y is a negative power of 10.  To do so, we force
% some rounding of precision by adding 300-300.

ydB = (10.*log10(y)+300)-300;
ydB(y(:)<=0) = nan;
end
