function [coh,freqx,alphax] = cyclo_coherence_2d(fs,alpha,M,plotswitch,x,y)
%
% Magnitude of the spectral coherence at the first four multiples of a
% cyclic frequency. alpha = 0 is left out because it is always 1.
% See cyclo_coherence_1d for the inputs.
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 6, y = x; end
alphax = (1:4)*alpha;
for k = 1:length(alphax)
    [c,freqx] = cyclo_coherence_1d(fs,alphax(k),M,0,x,y);
    coh(k,:) = abs(c); %#ok<AGROW>
end

if plotswitch == 1
    cyclo_waterfall(freqx,alphax,coh,[0.70 0.86 0.70])
    xlabel('f (Hz)'); ylabel('\alpha (Hz)')
    title('2-D Spectral Coherence')
end
