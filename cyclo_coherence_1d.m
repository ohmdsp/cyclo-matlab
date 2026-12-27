function [coh,freqx] = cyclo_coherence_1d(fs,alpha,M,plotswitch,x,y)
%
% Spectral coherence at one cyclic frequency. This is the spectral
% correlation divided by the power at the two frequencies being compared:
%
%   C(f) = S(f) / sqrt( Px(f + alpha/2) * Py(f - alpha/2) )
%
% The magnitude is between 0 and 1, whatever the signal level. With noise
% only, it is about 1/sqrt(M).
%
% INPUTS:
% fs            -   Sample rate of the input signals (Hz)
% alpha         -   Cyclic frequency (Hz)
% M             -   Number of blocks averaged. Must be more than 1. With a
%                   single block the answer is always 1.
% plotswitch    -   1 -> plots on, 0 -> plots off
% x and y       -   Input signals (if both then compute cross-coherence).
%                   y = conj(x) gives the conjugate coherence.
%
% OUTPUTS:
% coh           -   Complex spectral coherence
% freqx         -   Frequency axis (Hz)
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 6, y = x; end
if M < 2, error('M must be more than 1.'), end
[S,freqx,Px,Py] = scf_tsm(fs,alpha,M,4*1024,x,y);
coh = S./max(sqrt(Px.*Py),realmin);

if plotswitch == 1
    figure
    plot(freqx,abs(coh)); grid on
    xlim([freqx(1) freqx(end)]); ylim([0 1])
    xlabel('Frequency (Hz)'); ylabel('Magnitude')
    title(sprintf('Spectral Coherence at \\alpha = %g Hz',alpha))
end
