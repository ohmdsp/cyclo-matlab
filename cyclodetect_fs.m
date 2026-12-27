function [scd,freqx] = cyclodetect_fs(fs,alpha,M,plotswitch,x,y)
%
% Frequency-smoothed cyclic spectrum at one cyclic frequency. It takes one
% long FFT, and averages the complex products over M neighboring bins. This
% should agree with the time-smoothed version in cyclodetect_ts.
%
% INPUTS:
% fs            -   Sample rate of the input signals (Hz)
% alpha         -   Cyclic frequency, such as the symbol rate (Hz)
% M             -   Number of frequency bins averaged
% plotswitch    -   1 -> plots on, 0 -> plots off
% x and y       -   Input signals (if both then compute cross-spectra)
%
% OUTPUTS:
% scd           -   Complex spectral correlation
% freqx         -   Frequency axis (Hz)
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 6, y = x; end
x = x(:).';  y = y(:).';
N = length(x);
t = (0:N-1)/fs;
win = 0.54 - 0.46*cos(2*pi*(0:N-1)/(N-1));      % Hamming window

U = fft(win.*x.*exp(-1i*pi*alpha*t));           % x shifted down by alpha/2
V = fft(win.*y.*exp( 1i*pi*alpha*t));           % y shifted up by alpha/2
scd = fftshift(U.*conj(V))/(fs*sum(win.^2));
scd = conv(scd,ones(1,M)/M,'same');             % average over frequency
freqx = (0:N-1)*fs/N - fs/2;
scd(abs(freqx) > (fs-abs(alpha))/2) = 0;        % wrapped around

%-Generate Plots (optional)
if plotswitch == 1
    figure
    plot(freqx,abs(scd)); grid on; axis tight
    xlabel('Frequency (Hz)'); ylabel('Magnitude')
    title(sprintf('Frequency-Smoothed Cyclic Spectrum at \\alpha = %g Hz',alpha))
end
