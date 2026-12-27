function [scd,freqx] = cyclodetect_ts(fs,alpha,M,plotswitch,x,y)
%
% Time-smoothed cyclic spectrum at one cyclic frequency, with the frequency
% axis as fine as the signal length allows. Useful for wide bands with
% several signals.
%
% INPUTS:
% fs            -   Sample rate of the input signals (Hz)
% alpha         -   Cyclic frequency, such as the symbol rate (Hz)
% M             -   Number of blocks averaged. Use 8 or more. With one block
%                   there is no averaging, and noise looks like signal.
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
[scd,freqx] = scf_tsm(fs,alpha,M,length(x),x,y);

%-Generate Plots (optional)
if plotswitch == 1
    figure
    plot(freqx,abs(scd),'LineWidth',1.5); grid on; axis tight
    xlabel('Frequency (Hz)'); ylabel('Magnitude')
    title(sprintf('Time-Smoothed Cyclic Spectrum at \\alpha = %g Hz',alpha))
end
