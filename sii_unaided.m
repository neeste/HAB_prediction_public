function S = sii_unaided(D, Iov, Xov)
%SII_UNAIDED  Unaided Speech Intelligibility Index for the qVCV test material.
%
%   S = SII_UNAIDED(D) takes the data structure from hab_manuscript('data')
%   and returns the per-ear index in S.sii, with the per-token values in
%   S.sii_token and the measured stimulus spectra in S.E and S.N.
%
%   S = SII_UNAIDED(D, I, X) replaces the band importance weights, the
%   reference internal noise spectrum, or both, each as 18 values in the band
%   order below; [] keeps the standard's. The tables are from S. T. Neely's
%   records of ANSI S3.5-1997 rather than from a copy of it, so this exists to
%   let `sii_wsens.m` measure what the section 4.1 result would do if a column
%   were wrong. Nothing in the manuscript calls it with an override.
%
%   ANSI S3.5-1997, one-third-octave-band procedure, with self-speech masking
%   and the upward spread of masking. The level distortion factor is 1 at this
%   presentation level, since 65 dB SPL is near normal vocal effort, so it is
%   left out rather than carried as a constant.
%
%   The speech and noise spectra are measured from the distributed stimuli
%   rather than taken from the standard's tables. Each test token is a speech
%   waveform plus a noise waveform, and the matching practice token is the same
%   speech at 60 dB SNR, so subtracting the practice token from the test token
%   recovers the noise. Calibration: the stimuli are built with the speech
%   component at unit rms and the presentation software scales that to 65 dB
%   SPL, so a token's own speech rms maps to 65 dB SPL and the recovered noise
%   carries the same scale factor.
%
%   The spectra are measured over the speech-active part of each token, not the
%   whole file. Over the whole file the leading and trailing silence dilutes the
%   speech but not the noise, which puts every token's speech-to-noise ratio
%   about 1.6 dB below its nominal SNR; measured in speech, the ratios come back
%   at the nominal values within 0.6 dB (S.snr_meas against S.snr).
%
%   Band levels are cached in sii_bands.mat, so the index can be recomputed
%   without the stimulus waveforms. Delete that file to measure them again.

    if (nargin < 1), D = hab_manuscript('data'); end
    if (nargin < 2), Iov = []; end
    if (nargin < 3), Xov = []; end

    % --- ANSI S3.5-1997 one-third-octave bands -------------------------------
    fc  = [160 200 250 315 400 500 630 800 1000 1250 1600 2000 2500 3150 4000 5000 6300 8000];
    fhi = fc*2^(1/6);
    I   = [0.0083 0.0095 0.0150 0.0289 0.0440 0.0578 0.0653 0.0711 0.0818 ...   % Table 3
           0.0844 0.0882 0.0898 0.0868 0.0844 0.0771 0.0527 0.0364 0.0185];     % band importance
    X   = [0.6 -1.7 -3.9 -6.1 -8.2 -9.7 -10.8 -11.9 -12.5 ...                   % Table 1, reference
           -13.5 -15.4 -17.7 -21.2 -24.2 -25.9 -23.6 -15.8 -7.1];               % internal noise
    if (~isempty(Iov)), I = reshape(Iov,1,[]); end      % sensitivity analysis only
    if (~isempty(Xov)), X = reshape(Xov,1,[]); end

    B = stimulus_bands(fc, fhi);

    % --- per-ear index --------------------------------------------------------
    fa  = [250 500 750 1000 1500 2000 3000 4000 6000 8000];
    ne  = size(D.ac,1);  nt = size(B.E,1);
    sii = nan(ne,nt);
    for e = 1:ne
        hl = D.ac(e,:);
        if (any(~isfinite(hl))), continue, end
        T = interp1(log10(fa), hl, log10(fc), 'linear', 'extrap');
        T(fc < fa(1)) = hl(1);                % 160 and 200 Hz hold the 250 Hz threshold
        for j = 1:nt
            sii(e,j) = sii_band(B.E(j,:), B.N(j,:), T, X, I, fc, fhi);
        end
    end

    S = B;
    S.fc = fc;  S.I = I;  S.sii_token = sii;  S.sii = mean(sii,2);
end

% -----------------------------------------------------------------------------
function B = stimulus_bands(fc, fhi)
% One-third-octave speech and noise spectrum levels for the twenty test tokens.
    cache = 'sii_bands.mat';
    if (isfile(cache))
        B = load(cache);
        if (isequal(B.fc_check, fc)), return, end   % recompute if the bands changed
    end
    STIM = fullfile('..', 'distribution', 'qVCV_dist', 'VCVtest', 'Stimuli');
    if (~isfolder(STIM))
        error('sii_unaided:stimuli', ...
              'no cached band levels and the stimulus folder is not at %s', STIM);
    end
    cns = ["aba" "ada" "aga" "aka" "ana" "asa" "asha" "ata" "ava" "aza"];
    snr = [18 4 3 0 15 0 0 0 18 0];
    flo = fc/2^(1/6);  bw = fhi - flo;
    nt = 2*numel(cns);
    E = nan(nt,18);  N = nan(nt,18);  lab = strings(nt,1);
    dur = nan(nt,1); snrm = nan(nt,1);
    j = 0;
    for k = 1:numel(cns)
        for t = 1:2
            j = j + 1;  lab(j) = sprintf('%s_%d', cns(k), t);
            [a,fs] = audioread(fullfile(STIM,'practice',sprintf('VCV_%s_%d_60SNR.wav',cns(k),t)));
            b      = audioread(fullfile(STIM,'test',    sprintf('VCV_%s_%d_%dSNR.wav',cns(k),t,snr(k))));
            n = min(numel(a),numel(b));  a = a(1:n);  b = b(1:n);
            z = b - a;                                      % the noise waveform
            cal = 65 - 20*log10(rms(a));                    % speech rms is 65 dB SPL
            env = sqrt(movmean(a.^2, round(0.010*fs)));
            act = env > max(env)/10;                        % within 20 dB of the peak
            E(j,:) = bandspl(a(act),fs,flo,fhi) + cal - 10*log10(bw);
            N(j,:) = bandspl(z(act),fs,flo,fhi) + cal - 10*log10(bw);
            dur(j) = sum(act)/fs;
            snrm(j) = 20*log10(rms(a(act))/rms(z(act)));
        end
    end
    B = struct('E',E,'N',N,'lab',lab,'snr',repelem(snr,2),'dur',dur, ...
               'snr_meas',snrm,'fc_check',fc);
    save(cache, '-struct', 'B');
end

% -----------------------------------------------------------------------------
function L = bandspl(x, fs, flo, fhi)
    nfft = 2^nextpow2(numel(x));
    P = abs(fft(x,nfft)).^2 / numel(x)^2 * 2;       % one-sided power re full scale
    f = (0:nfft-1)'*fs/nfft;
    L = nan(1,numel(flo));
    for i = 1:numel(flo)
        m = f >= flo(i) & f < fhi(i);
        L(i) = 10*log10(sum(P(m)) + eps);
    end
end

% -----------------------------------------------------------------------------
function s = sii_band(E, N, T, X, I, fc, fhi)
    V = E - 24;                     % self-speech masking
    B = max(N, V);
    C = -80 + 0.6*(B + 10*log10(fc) - 6.353);
    Z = nan(1,18);  Z(1) = B(1);
    for i = 2:18
        k = 1:i-1;
        Z(i) = 10*log10( 10^(0.1*N(i)) + ...
               sum(10.^(0.1*(B(k) + 3.32*C(k).*log10(fc(i)./fhi(k))))) );
    end
    Dd = max(Z, X + T);             % equivalent disturbance spectrum level
    K  = min(max((E - Dd + 15)/30, 0), 1);
    s  = sum(I .* K);               % L_i = 1, see the header
end
