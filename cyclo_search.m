function [stat,alphas] = cyclo_search(fs,alphas,M,plotswitch,x,y)
%
% Looks for unknown cyclic frequencies. For each cyclic frequency it finds
% the largest spectral coherence over all frequencies.
%
% The features are very narrow in alpha, about fs/length(x) wide. Use steps
% of half that or less, or the search can step right over them.
%
% INPUTS:
% fs            -   Sample rate (Hz)
% alphas        -   Cyclic frequencies to test (Hz)
% M             -   Number of blocks averaged
% plotswitch    -   1 -> plots on, 0 -> plots off
% x and y       -   Input signals. y = conj(x) searches for the conjugate
%                   features, such as twice the carrier for BPSK.
%
% OUTPUTS:
% stat          -   Largest coherence magnitude at each cyclic frequency
% alphas        -   The cyclic frequencies
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 6, y = x; end
nfft = 2^nextpow2(2*floor(length(x)/(M+1)));
stat = zeros(size(alphas));
for k = 1:length(alphas)
    [S,~,Px,Py] = scf_tsm(fs,alphas(k),M,nfft,x,y);
    stat(k) = max(abs(S)./max(sqrt(Px.*Py),realmin));
end

if plotswitch == 1
    figure
    plot(alphas,stat); grid on; axis tight; ylim([0 1])
    xlabel('\alpha (Hz)'); ylabel('Largest coherence')
    title('Cyclic Frequency Search')
end
