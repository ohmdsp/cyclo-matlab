% Script: cyclo_fdm_test.m
%
% The file fdm_test.mat has eight simulated FSK signals side by side in
% frequency, each with its own symbol rate except for two that share 1000 Hz.
% The cyclic spectrum at one symbol rate shows which signals have that rate.
%
% Author: drohm
%------------------------------------------------------------------------
clear; close all; clc

load fdm_test.mat                       % x and fs
x = x - mean(x);
fc = [-116 -96 -76 -36 4 44 84 104]*1e3;        % signal frequencies (Hz)
rb = [800 1800 1200 1600 2400 1000 2000 1000];  % their symbol rates (Hz)

%-Add noise to set the SNR over the full sample rate
snr_db = 0;
pn = mean(abs(x).^2)/10^(snr_db/10);
x = x + sqrt(pn/2)*(randn(size(x)) + 1i*randn(size(x)));

M = 16;                                 % blocks averaged
rates = sort(unique(rb));

figure
[S,f] = cyclodetect_ts(fs,0,M,0,x);
plot(f/1e3,10*log10(S)); grid on; axis tight
xlabel('Frequency (kHz)'); ylabel('dB/Hz'); title('Power Spectral Density')

figure
for k = 1:length(rates)
    [S,f] = cyclodetect_ts(fs,rates(k),M,0,x);
    S = abs(S);
    subplot(length(rates),1,k)
    plot(f/1e3,S/max(S),'LineWidth',1); grid on; axis tight
    ylabel(sprintf('%d Hz',rates(k)))
    found = false(size(fc));
    for m = 1:length(fc)
        found(m) = max(S(abs(f-fc(m)) < 4000)) > 0.5*max(S);
    end
    fprintf('Symbol rate %4d Hz found at:%s kHz\n',rates(k), ...
            sprintf(' %d',fc(found)/1e3))
end
xlabel('Frequency (kHz)')
