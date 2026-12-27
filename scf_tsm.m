function [S,f,Pu,Pv] = scf_tsm(fs,alpha,nblk,nfft,x,y)
%
% Spectral correlation function (cyclic spectrum) by time smoothing.
% All of the cyclospec, cyclo_coherence and cyclodetect_ts functions use this.
%
%   S(f) = average over blocks of  X(f + alpha/2) * conj( Y(f - alpha/2) )
%
% x is shifted down by alpha/2 and y is shifted up by alpha/2, so the two
% frequencies being compared land in the same FFT bin. The shifts use the
% time from the start of the signal, not from the start of each block. This
% keeps the phase right from block to block. The complex products are
% averaged. Averaging magnitudes would not measure correlation.
%
% INPUTS:
% fs        - sample rate (Hz)
% alpha     - cyclic frequency (Hz)
% nblk      - number of blocks to average (50% overlap, Hann window)
% nfft      - FFT size (zero padded if longer than a block)
% x, y      - input signals. Leave out y for the auto cyclic spectrum.
%             Use y = conj(x) for the conjugate cyclic spectrum.
%
% OUTPUTS:
% S         - complex spectral correlation, same units as a power spectral
%             density. alpha = 0 gives the usual power spectral density.
% f         - frequency axis (Hz)
% Pu, Pv    - power spectral density of x at f + alpha/2 and y at f - alpha/2
%
% The frequency resolution is about 2*fs/block length. The resolution in
% alpha is about fs/length(x), which is much finer.
%
% Author: drohm
%--------------------------------------------------------------------------

if nargin < 6, y = x; end
x = x(:).';  y = y(:).';
N = length(x);
if length(y) ~= N, error('x and y must be the same length.'), end

hop = floor(N/(nblk+1));                % 50% overlap
blk = 2*hop;
if hop < 4, error('Too many blocks for this signal length.'), end
if nfft < blk, nfft = 2^nextpow2(blk); end

t = (0:N-1)/fs;
u = x.*exp(-1i*pi*alpha*t);             % x shifted down by alpha/2
v = y.*exp( 1i*pi*alpha*t);             % y shifted up by alpha/2

win = 0.5 - 0.5*cos(2*pi*((0:blk-1).'+0.5)/blk);
idx = bsxfun(@plus,(1:blk).',(0:nblk-1)*hop);     % one column for each block
U = fft(bsxfun(@times,win,reshape(u(idx),blk,nblk)),nfft,1);
V = fft(bsxfun(@times,win,reshape(v(idx),blk,nblk)),nfft,1);

scale = 1/(nblk*fs*sum(win.^2));
S  = scale*fftshift(sum(U.*conj(V),2).');         % complex average
Pu = scale*fftshift(sum(abs(U).^2,2).');
Pv = scale*fftshift(sum(abs(V).^2,2).');
f  = (0:nfft-1)*fs/nfft - fs/2;

% Past these edges one of the two frequencies is outside the sampled band
% and has wrapped around, so there is nothing real to measure.
S(abs(f) > (fs-abs(alpha))/2) = 0;
