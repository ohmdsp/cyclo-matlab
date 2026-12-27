function [scd,freqx,alphax] = cyclospec_2d(fs,alpha,M,L,plotswitch,x,y)
%
% Cyclic spectrum (spectral correlation) at alpha = 0 and the first four
% multiples of a cyclic frequency, by time smoothing. The row at alpha = 0
% is the usual power spectral density.
%
% INPUTS:
% fs            -   Sample rate of the input signals (Hz)
% alpha         -   Cyclic frequency step, usually the symbol rate (Hz)
% M             -   Number of blocks averaged coherently (complex average)
% L             -   Number of records whose magnitudes are averaged. Use 1
%                   unless the signal isn't coherent for the whole length.
% plotswitch    -   1 -> plots on, 0 -> plots off
% x and y       -   Input signals (if both then compute cross-spectra)
%
% OUTPUTS:
% scd           -   Magnitude, one row for each cyclic frequency
% freqx         -   Frequency axis (Hz)
% alphax        -   Cyclic frequency axis (Hz)
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 7, y = x; end
alphax = (0:4)*alpha;
for k = 1:length(alphax)
    [scd(k,:),freqx] = cyclospec_1d(fs,alphax(k),M,L,0,x,y); %#ok<AGROW>
end

if plotswitch == 1
    cyclo_waterfall(freqx,alphax,scd,[0.9482 0.8157 0.6443])
    xlabel('f (Hz)'); ylabel('\alpha (Hz)')
    title('2-D Cyclic Spectrum (Spectral Correlation)')
end
