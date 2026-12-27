function y = freq_shift(fnew,fold,x,fs)
% Author: D.R.Ohm
% Moves a signal from center frequency fold to center frequency fnew.
%
% INPUTS:
% fnew - desired center frequency (Hz)
% fold - center frequency that data in x is currently at (Hz)
% x - complex signal data sequence (row or column)
% fs - sampling rate of x (Hz)
%
% OUTPUTS:
% y - frequency shifted complex signal, same shape as x
% -------------------------------------------------------------------------

n = reshape(0:numel(x)-1,size(x));
y = x.*exp(1i*2*pi*(fnew-fold)/fs*n);
