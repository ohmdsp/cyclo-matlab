function [sigout,fs,rb,symb] = bpskgen(N,lmess,fcarr,samples,wgnvar,plotswitch,rolloff)
%
% Generate a BPSK signal in white Gaussian noise. The signal power is 1, so
% the SNR over the full sample rate is -10*log10(wgnvar) dB.
%
% INPUT:
% N             - number of symbols
% lmess         - time duration of message (seconds)
% fcarr         - carrier frequency (Hz), up to a quarter of the sample rate
% samples       - samples per symbol
% wgnvar        - variance (power) of the complex noise
% plotswitch    - generate plots 1->plots on, 0->plots off
% rolloff       - optional. Leave out for rectangular pulses. A number from
%                 0 to 1 (not 0) gives square root raised cosine pulses.
%
% OUTPUT:
% sigout        - output bpsk signal (complex, 1 x N*samples)
% fs            - sample rate of the output signal (Hz)
% rb            - symbol rate (Hz)
% symb          - the symbols, +/- 1
%
% Author: drohm
%--------------------------------------------------------------------------

rb = N/lmess;                           % symbol rate
fs = rb*samples;                        % sample rate
td = (0:N*samples-1)/fs;                % time vector
if abs(fcarr) > fs/4
    error('Carrier frequency must be no more than %g Hz (fs/4).',fs/4)
end

%-Generate BPSK symbols
symb = 2*(rand(1,N) > 0.5) - 1;

%-Shape the pulses
if nargin < 7 || isempty(rolloff)
    xsig = kron(symb,ones(1,samples));          % rectangular
else
    span = 10;                                  % symbols on each side
    h = srrc_pulse(rolloff,span,samples);
    up = zeros(1,(N+2*span)*samples);
    up((0:N+2*span-1)*samples+1) = [symb(end-2*span+1:end) symb];
    xsig = filter(h,1,up);
    xsig = xsig(2*span*samples+(1:N*samples));
end

%-Add noise, half of the power in I and half in Q
wn = sqrt(wgnvar/2)*(randn(size(xsig)) + 1i*randn(size(xsig)));

%-Mix with the carrier
sigout = xsig.*exp(1i*2*pi*fcarr*td) + wn;

%-Generate Plots (optional)
if plotswitch == 1
    figure
    show = td <= 40/rb;                         % first 40 symbols
    subplot(3,1,1)
    plot(td(show),xsig(show)); ylim([-2 2]); grid on
    xlabel('Time (s)'); ylabel('Amplitude'); title('Symbols')

    subplot(3,1,2)
    plot(td(show),real(sigout(show))); grid on
    xlabel('Time (s)'); ylabel('Amplitude')
    title('BPSK Waveform with Noise (real part)')

    subplot(3,1,3)
    [P,f] = scf_tsm(fs,0,32,1024,sigout);
    plot(f,10*log10(P)); axis tight; grid on
    xlabel('Frequency (Hz)'); ylabel('dB/Hz'); title('Power Spectral Density')
end

%--------------------------------------------------------------------------
function h = srrc_pulse(a,span,sps)
% Square root raised cosine, scaled so the signal power is 1.
t = (-span*sps:span*sps)/sps;
h = zeros(size(t));
for k = 1:length(t)
    if t(k) == 0
        h(k) = 1 - a + 4*a/pi;
    elseif abs(abs(4*a*t(k)) - 1) < 1e-9
        h(k) = a/sqrt(2)*((1+2/pi)*sin(pi/(4*a)) + (1-2/pi)*cos(pi/(4*a)));
    else
        h(k) = (sin(pi*t(k)*(1-a)) + 4*a*t(k)*cos(pi*t(k)*(1+a))) / ...
               (pi*t(k)*(1-(4*a*t(k))^2));
    end
end
h = h*sqrt(sps/sum(h.^2));
