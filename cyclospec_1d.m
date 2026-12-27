function [scd,freqx,phs] = cyclospec_1d(fs,alpha,M,L,plotswitch,x,y)
%
% Cyclic spectrum (spectral correlation) at one cyclic frequency, by time
% smoothing.
%
% The cyclic correlation function and the spectral correlation function are
% a Fourier transform pair, like the correlation and the power spectral
% density of a stationary signal. Unlike the power spectral density, the
% spectral correlation is complex, so it also has a phase.
%
% INPUTS:
% fs            -   Sample rate of the input signals (Hz)
% alpha         -   Cyclic frequency, such as the symbol rate (Hz)
% M             -   Number of blocks averaged coherently (complex average)
% L             -   Number of records whose magnitudes are averaged. Use 1
%                   unless the signal isn't coherent for the whole length.
% plotswitch    -   1 -> plots on, 0 -> plots off
% x and y       -   Input signals (if both then compute cross-spectra).
%                   y = conj(x) gives the conjugate cyclic spectrum.
%
% OUTPUTS:
% scd           -   Magnitude of the spectral correlation
% freqx         -   Frequency axis (Hz)
% phs           -   Phase of the spectral correlation (radians)
%
% M sets the trade between noise and frequency resolution. More blocks give
% less noise, but each block is shorter, so the resolution is coarser.
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 7, y = x; end
nfft = 4*1024;
recordsize = floor(length(x)/L);

scd = 0;  total = 0;
for j = 1:L
    idx = (j-1)*recordsize + (1:recordsize);
    [S,freqx] = scf_tsm(fs,alpha,M,nfft,x(idx),y(idx));
    scd = scd + abs(S)/L;
    % put the phase back to the start of the signal
    total = total + S*exp(-1i*2*pi*alpha*(idx(1)-1)/fs)/L;
end
phs = angle(total);

%-Generate Plots (optional)
if plotswitch == 1
    figure
    subplot(2,1,1)
    plot(freqx,scd); grid on; axis tight
    xlabel('Frequency (Hz)'); ylabel('Magnitude')
    title(sprintf('Cyclic Spectrum at \\alpha = %g Hz',alpha))
    subplot(2,1,2)
    show = scd > 0.05*max(scd);         % phase means nothing without signal
    plot(freqx(show),180/pi*phs(show),'r.'); grid on
    xlim([freqx(1) freqx(end)]); ylim([-180 180])
    xlabel('Frequency (Hz)'); ylabel('Phase (deg)')
    title(sprintf('Cyclic Phase Spectrum at \\alpha = %g Hz',alpha))
end
