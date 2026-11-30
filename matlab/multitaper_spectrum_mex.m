function [mt_spectrum, sfreqs] = multitaper_spectrum_mex(data, Fs, varargin)
%MULTITAPER_SPECTRUM_MEX  Compute the multitaper spectrum for time series data
%
%   Usage:
%       [spect,sfreqs] = multitaper_spectrum_mex(data, Fs, frequency_range, taper_params, NFFT, detrend_opt, weighting, plot_on, verbose, xyflip)
%       [spect,sfreqs] = multitaper_spectrum_mex(data, Fs, 'Name', Value, ...)
%
%   The inputs are the same as multitaper_spectrogram, except window_params: the spectrum uses a
%   single window that spans all of the data.
%
%   Input:
%       data: <number of samples> x 1 vector - time series data -- required
%       Fs: double - sampling frequency in Hz -- required
%
%       (Can be positional or name-value pair arguments)
%       frequency_range: 1x2 vector - [<min frequency>, <max frequency>] (default: [0 nyquist])
%       taper_params: 1x2 vector - [<time-halfbandwidth product>, <number of tapers>] (default: [5 9])
%       NFFT: double - minimum FFT length; the FFT uses max(2^nextpow2(<window samples>),
%             2^nextpow2(NFFT)), so larger values add zero padding for interpolation (default: 0)
%       detrend_opt: string - detrend data window ('linear' (default), 'constant', 'off')
%       weighting: string - weighting of tapers ('unity' (default), 'eigen', 'adapt')
%       plot_on: boolean to plot results (default: true)
%       verbose: boolean to display spectrogram properties (default: true)
%       xyflip: boolean - return the spectrum as a 1xF row instead of an Fx1 column (default: false)
%
%       (Name-value only)
%       tapers: <number of samples> x <number of tapers> matrix - precomputed DPSS tapers, e.g. from
%               dpss(length(data), TW, K). Skips taper computation so tapers can be reused across
%               calls; the number of tapers comes from the matrix (taper_params is only used for display).
%       taper_eigenvalues: <number of tapers> x 1 vector - eigenvalues of the supplied tapers (second
%               output of dpss). Required only for 'eigen' or 'adapt' weighting.
%
%   Output:
%       spect: Fx1 vector of spectral power
%       sfreqs: 1xF vector of frequency bins for the spectrum
%
%   Example:
%       Fs = 200;
%       t = (1/Fs):(1/Fs):100;
%       y = 2*sin(2*pi*t*15) + sin(2*pi*t*10) + .3*sin(2*pi*t*5);
%       [spect, sfreqs] = multitaper_spectrum_mex(y,Fs,[.5 30],[5 9]);
%
%       %Reuse precomputed tapers across many signals of the same length
%       [tapers, eigenvalues] = dpss(length(y), 5, 9);
%       [spect, sfreqs] = multitaper_spectrum_mex(y,Fs,[.5 30],[5 9],'tapers',tapers,'plot_on',false);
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
%
% ********************************************************************

%% PROCESS DATA AND PARAMETERS
assert(nargin>= 2, 'Must include data and sampling rate (Fs)');

%The spectrum takes the same optional inputs as multitaper_spectrogram, minus window_params.
%Count the positional optional inputs: they end at the first parameter name. Names are matched
%the way inputParser matches them (case-insensitive, and a leading part of a name counts, e.g. the
%documented 'NFFT' for 'NFFT_val'). Option values such as 'linear' or 'eigen' are not the start
%of any parameter name, so they are correctly treated as positional values.
parameter_names = {'frequency_range', 'taper_params', 'window_params', 'NFFT_val', 'detrend_opt', ...
    'weighting', 'plot_on', 'verbose', 'xyflip', 'tapers', 'taper_eigenvalues'};
num_positional = length(varargin);
for arg_ind = 1:length(varargin)
    arg = varargin{arg_ind};
    %isa is used rather than isstring, which does not exist before R2016b
    if isa(arg, 'string')
        arg = char(arg);
    end
    if ischar(arg) && ~isempty(arg) && any(strncmpi(arg, parameter_names, length(arg)))
        num_positional = arg_ind - 1;
        break
    end
end
positional_args = varargin(1:num_positional);
name_value_args = varargin(num_positional+1:end);
input_names = name_value_args(1:2:end);

assert(~any(strcmpi(input_names, 'window_params')), ...
    'window_params is not an input to %s: the spectrum always uses one window spanning all of the data', mfilename);

%Set the spectrum to be one big window
window_params = [length(data)/Fs length(data)/Fs];

%Build the spectrogram inputs. window_params is the spectrogram's third positional input, so it is
%inserted after frequency_range and taper_params when those are given positionally, and passed by
%name otherwise.
if num_positional >= 2
    spectrogram_positional = [positional_args(1:2), {window_params}, positional_args(3:end)];
elseif isempty(name_value_args)
    %Missing frequency_range / taper_params are empty, which selects their defaults
    spectrogram_positional = [positional_args, cell(1, 2 - num_positional), {window_params}];
else
    spectrogram_positional = positional_args;
    name_value_args = [name_value_args, {'window_params', window_params}];
    input_names = name_value_args(1:2:end);
end

%Read plot_on (default true), then turn off the spectrogram's own plotting.
%plot_on is the spectrogram's 7th positional input.
plot_on = true;
plot_on_name_ind = find(strcmpi(input_names, 'plot_on'), 1);
if length(spectrogram_positional) >= 7
    %plot_on given positionally
    if ~isempty(spectrogram_positional{7})
        plot_on = spectrogram_positional{7};
    end
    spectrogram_positional{7} = false;
elseif ~isempty(plot_on_name_ind)
    %plot_on given as a name-value pair
    plot_on = name_value_args{2 * plot_on_name_ind};
    name_value_args{2 * plot_on_name_ind} = false;
else
    %plot_on not given
    name_value_args = [name_value_args, {'plot_on', false}];
end
spectrogram_args = [spectrogram_positional, name_value_args];

try
    [mt_spectrum, ~, sfreqs] = multitaper_spectrogram_mex(data, Fs, spectrogram_args{:});
catch ME
    warning(ME.message)
    warning(['Mex file execution error for system: ' computer ' . Reverting to matlab version']);
    [mt_spectrum, ~, sfreqs] = multitaper_spectrogram(data, Fs, spectrogram_args{:});
end

if plot_on
    plot(sfreqs,nanpow2db(mt_spectrum));
    xlabel('Frequency (Hz)');
    ylabel('Power (dB)');
    grid on
    title('Multitaper Power Spectral Density')
end
end


%% POW2DB FOR NAN ENTRIES

function ydB = nanpow2db(y)
%NANPOW2DB  Power to dB conversion, setting zero or negative power to NaN
%   Local copy of the helper in multitaper_spectrogram.m, so plotting does not depend on
%   another toolbox being on the path. 300 is added and subtracted so that negative powers
%   of 10 convert to exact integers in dB.
ydB = (10.*log10(y)+300)-300;
ydB(y(:)<=0) = nan;
end
