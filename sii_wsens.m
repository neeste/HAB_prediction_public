function R = sii_wsens(ndraw)
%SII_WSENS  Does section 4.1's result depend on the ANSI S3.5-1997 tables?
%
%   The band importance weights and the reference internal noise spectrum in
%   sii_unaided.m come from S. T. Neely's records of ANSI S3.5-1997, not from a
%   copy of the standard. The behavior checks in sec_sii cannot catch an error
%   in either column, because a constant that shifts every ear alike leaves the
%   correlations alone. This recomputes the index under deliberately wrong
%   tables and asks whether the three claims the manuscript makes survive.
%
%   The claims, from section 4.1 (manuscript section 4.4 text, line 235):
%     V1  the index does not predict benefit: cross-validated R-squared alone
%         below the -1/n obtained by predicting the cohort mean;
%     V2  it predicts the two functional averages less well than the audiogram,
%         which reaches 0.749 unaided and 0.502 aided;
%     V3  added as a fourth term its improvement is not distinguishable from
%         none.
%
%   Note what this does NOT bear on. The aided speech intelligibility index of
%   section 4.5, which correlates +0.28 with the residual, is the figure the
%   Audioscan Verifit prints, read from the workbook by sii_column. It is not
%   computed here and no error in these tables can reach it.
%
%   R = SII_WSENS(NDRAW) uses NDRAW random draws per family (default 200).

    if (nargin < 1), ndraw = 200; end
    D = hab_manuscript('data');

    % The tables as sii_unaided holds them, for perturbing.
    I0 = [0.0083 0.0095 0.0150 0.0289 0.0440 0.0578 0.0653 0.0711 0.0818 ...
          0.0844 0.0882 0.0898 0.0868 0.0844 0.0771 0.0527 0.0364 0.0185];
    X0 = [0.6 -1.7 -3.9 -6.1 -8.2 -9.7 -10.8 -11.9 -12.5 ...
          -13.5 -15.4 -17.7 -21.2 -24.2 -25.9 -23.6 -15.8 -7.1];

    fprintf('\n  %-34s %6s %6s %8s %8s %8s %8s\n', 'tables', 'mean', 'r(PC)', ...
            'R2 alone', 'R2 unaid', 'R2 aided', 'd R2(4th)');
    fprintf('  %s\n', repmat('-', 1, 86));

    R = struct();
    R.base = one_case('the standard''s own values', D, [], [], true);

    % ---- named distortions -------------------------------------------------
    R.flat  = one_case('importance flat, 1/18 each', D, ones(1,18)/18, []);
    R.up    = one_case('importance shifted up a band', D, shiftw(I0, +1), []);
    R.down  = one_case('importance shifted down a band', D, shiftw(I0, -1), []);
    R.rev   = one_case('importance reversed', D, fliplr(I0), []);
    R.xp5   = one_case('internal noise +5 dB', D, [], X0 + 5);
    R.xm5   = one_case('internal noise -5 dB', D, [], X0 - 5);
    R.xp10  = one_case('internal noise +10 dB', D, [], X0 + 10);
    R.xm10  = one_case('internal noise -10 dB', D, [], X0 - 10);
    R.xflat = one_case('internal noise flat at -12.5 dB', D, [], -12.5*ones(1,18));

    % ---- random families ---------------------------------------------------
    fprintf('\n  %d random draws per family, worst case by |d R2(4th)| shown\n', ndraw);
    rng(11);
    R.rndI  = family('importance, 20%% lognormal', D, ndraw, true,  false, I0, X0);
    R.rndX  = family('internal noise, +/-3 dB',    D, ndraw, false, true,  I0, X0);
    R.rndIX = family('both at once',               D, ndraw, true,  true,  I0, X0);

    % ---- verdicts ----------------------------------------------------------
    nm = fieldnames(R);
    a2 = []; r2a = []; lu = []; la = []; d4 = [];
    for i = 1:numel(nm)
        c = R.(nm{i});
        r2a(end+1) = c.r2alone;  lu(end+1) = c.r2u; %#ok<AGROW>
        la(end+1)  = c.r2a;      d4(end+1) = c.dr2; %#ok<AGROW>
        a2(end+1)  = c.base;                        %#ok<AGROW>
    end
    fprintf('\n  VERDICTS ACROSS EVERY CASE ABOVE\n');
    fprintf('  %-46s %s\n', 'V1 R2 alone stays below the cohort mean', ...
            tf(all(r2a < R.base.null)));
    fprintf('     worst (highest) R2 alone %.3f against the %.3f baseline\n', ...
            max(r2a), R.base.null);
    fprintf('  %-46s %s\n', 'V2 below the audiogram on both levels', ...
            tf(all(lu < 0.749) && all(la < 0.502)));
    fprintf('     worst %.3f unaided against 0.749, %.3f aided against 0.502\n', ...
            max(lu), max(la));
    fprintf('  %-46s %s\n', 'V3 fourth-term gain stays inside the noise', 'see below');
    fprintf('     d R2 ranges %+.3f to %+.3f against the reported %+.3f\n', ...
            min(d4), max(d4), R.base.dr2);

    % The reported claim rests on a bootstrap interval, not on d R2, so run it
    % on the case that gains the most.
    [~, iw] = max(d4);
    fprintf('\n  bootstrap on the most favorable case (%s):\n', nm{iw});
    boot(D, R.(nm{iw}).I, R.(nm{iw}).X);
    fprintf('  baseline, for comparison:\n');
    boot(D, [], []);
end

% -----------------------------------------------------------------------------
function c = one_case(lbl, D, Iov, Xov, verbose)
    if (nargin < 5), verbose = false; end
    Q = sii_unaided(D, Iov, Xov);
    v = Q.sii;
    a = D.mAid & isfinite(v);
    k = a;
    c.I = Iov;  c.X = Xov;
    c.base = mean(v(isfinite(v)));
    c.rpc  = corr(v(a), D.pc(a));
    c.null = -1/sum(a);
    c.r2alone = r2_benefit(zeros(sum(k),0), v(k), D, k);
    c.r2u = loo_r2(v(k), D.pptaU(k));
    c.r2a = loo_r2(v(k), D.pptaA(k));
    Xs = [D.pta(k) D.pta3(k) D.pc(k)];
    c.r2sel = r2_benefit(Xs, [], D, k);
    c.r2add = r2_benefit(Xs, v(k), D, k);
    c.dr2 = c.r2add - c.r2sel;
    fprintf('  %-34s %6.3f %6.3f %8.3f %8.3f %8.3f %+8.3f\n', lbl, ...
            c.base, c.rpc, c.r2alone, c.r2u, c.r2a, c.dr2);
    if (verbose)
        fprintf('  %-34s R2 selected %.3f, cohort-mean baseline %.3f\n', '', ...
                c.r2sel, c.null);
    end
end

function c = family(lbl, D, ndraw, pI, pX, I0, X0)
% Draw NDRAW perturbed table sets and keep the one that most favors the index.
    best = -inf; c = [];
    for d = 1:ndraw
        Iov = []; Xov = [];
        if (pI)
            Iov = I0 .* exp(0.20*randn(1,18));   % 20% multiplicative spread
            Iov = Iov / sum(Iov);                % the standard's weights sum to 1
        end
        if (pX), Xov = X0 + 6*(rand(1,18) - 0.5); end   % +/- 3 dB per band
        Q = sii_unaided(D, Iov, Xov);
        v = Q.sii;
        k = D.mAid & isfinite(v);
        Xs = [D.pta(k) D.pta3(k) D.pc(k)];
        g = r2_benefit(Xs, v(k), D, k) - r2_benefit(Xs, [], D, k);
        if (g > best), best = g; bI = Iov; bX = Xov; end
    end
    c = one_case(sprintf(lbl), D, bI, bX);
end

function boot(D, Iov, Xov)
    Q = sii_unaided(D, Iov, Xov);
    v = Q.sii;  k = D.mAid & isfinite(v);
    Xs = [D.pta(k) D.pta3(k) D.pc(k)];
    es = loo(Xs, D.pptaA(k), D.pptaU(k)) - D.ahab(k);
    ev = loo([Xs v(k)], D.pptaA(k), D.pptaU(k)) - D.ahab(k);
    dd = es.^2 - ev.^2;
    rng(7);
    B = 10000; n = numel(dd); bs = zeros(B,1);
    for b = 1:B, bs(b) = mean(dd(randi(n,n,1))); end
    ci = prctile(bs, [2.5 97.5]);
    fprintf('    mean reduction %+.2f dB-sq, 95%% interval %+.2f to %+.2f, worse in %.0f%% of resamples\n', ...
            mean(dd), ci(1), ci(2), 100*mean(bs < 0));
end

% -----------------------------------------------------------------------------
function r2 = r2_benefit(X, extra, D, k)
% suprow's scoring, without the printing: predict the aided average, subtract
% from the measured unaided one, score against measured benefit.
    if (~isempty(extra)), X = [X extra]; end
    p = loo(X, D.pptaA(k), D.pptaU(k));
    y = D.ahab(k);
    r2 = 1 - sum((p - y).^2) / sum((y - mean(y)).^2);
end

function p = loo(X, target, u)
    n = numel(target); p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        b = [ones(n-1,1) X(tr,:)] \ target(tr);
        p(i) = u(i) - [1 X(i,:)] * b;
    end
end

function r2 = loo_r2(X, y)
    n = numel(y); p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        b = [ones(numel(tr),1) X(tr,:)] \ y(tr);
        p(i) = [1 X(i,:)] * b;
    end
    r2 = 1 - sum((p-y).^2) / sum((y-mean(y)).^2);
end

function w = shiftw(I, k)
    if (k > 0), w = [I(1) I(1:end-1)]; else, w = [I(2:end) I(end)]; end
    w = w / sum(w);
end

function s = tf(b)
    if (b), s = 'HOLDS'; else, s = 'FAILS'; end
end
