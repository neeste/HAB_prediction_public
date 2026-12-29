% HAB_MANUSCRIPT  Reproduce every numbered value in the manuscript
%
%   Bosen, Harris and Neely, "Predicting hearing-aid benefit before
%   fitting".
%
% Run from the folder holding the four data files:
%   QuickTests_DATA.xlsx   audiogram, RHHI-S, per-block qVCV scores
%   qvcv_ccm.mat           consonant confusion matrices
%   qcls_data.mat          categorical loudness contours
%   benefit.mat            archived pPTA, unaided and aided
%
% Output is printed in manuscript order, labeled by section and table.
% The pPTA values in the qVCV sheet of the workbook are produced by the
% data-collection software using an earlier method and are NOT used; every
% pPTA here comes from benefit.mat.
% The script is self-contained on purpose: it shares no code with
% hab_prediction.m or qt_clinic.m, so a co-author or reviewer can read it
% end to end and check any single number without tracing another file.
%
%   hab_manuscript          print everything
%   S = hab_manuscript      also return the assembled data and results
%   S = hab_manuscript('data')      assemble and return without printing
%   S = hab_manuscript('figdata')   write figs/figdata.json and return it
%   S = hab_manuscript('prespec')   the model table in section 1 of
%                                   PRESPECIFICATION.md
%
% The suppression check in section 4.4 needs Yi Shen's fitted parameters at
%   ../Data/lab_fitted_39_suppression_parameters.csv
% which are his unpublished data and are deliberately NOT in this repository.
% Without that file the check reports 'skipped' and nothing else changes.
%
% The manuscript's figures are the PLT drawings in figs/, generated from
% figs/figdata.json by figs/gen_fig1.py, gen_fig2.py and gen_fig3.py. After
% any change to the analysis, run hab_manuscript('figdata') and then those
% three generators. The MATLAB figures this script writes are for looking
% at; they are not the ones the manuscript uses.

function S = hab_manuscript(mode)
    warning('off','MATLAB:rankDeficientMatrix');
    D = load_all;
    if (nargin > 0 && strcmpi(mode,'data'))
        [D.X, D.nm] = candidates(D);
        D.y = D.ahab(D.mAid);
        S = D; return;
    end
    if (nargin > 0 && strcmpi(mode,'figdata'))
        S = figdata(D); return;
    end
    if (nargin > 0 && strcmpi(mode,'prespec'))
        S = prespec(D); return;
    end
    R = struct;
    line('DATA', sprintf('%d ears in the workbook; %d with audiogram, qVCV and RHHI-S; %d of those with qCLS; %d aided', ...
        numel(D.id), sum(D.mFull), sum(D.mFull & D.hasCLS), sum(D.mAid)));

    R.t1  = table1(D);
    R.s22 = sec22(D);
    R.s26 = sec26(D);
    R.s32 = sec32(D);
    R.s33 = sec33(D);
    [R.t2, R.t3] = tables23(D);
    R.rep = sec_reparam(D);
    R.t4  = table4(D);
    R.s35 = sec35(D);
    R.blk = sec_blocks(D);
    R.alt  = sec_alternatives(D);
    R.fit  = sec_fitting(D);
    R.boot = sec_bootstrap(D);
    R.head = sec_headroom(D, R.boot);
    R.fvar = sec_fitvar(D, R.fit);
    R.odev = sec_owndev(D, R.fit);
    R.sup  = sec_suppression(D);
    R.sii  = sec_sii(D);
    R.qicc = sec_qcls_icc(D);
    R.lp   = sec_labper(D);
    R.sabv = sec_sabv(D);
    R.clin = sec_clinical(D);
    R.fig = make_figures(D);

    if (nargout), S = R; end %#ok<NASGU>
    fprintf('\n');
end

%% ======================================================================
%  TABLE 1  participant characteristics
%  ======================================================================

function T = table1(D)
    head('TABLE 1', 'Participant characteristics');
    f = D.mFull; a = D.mAid;
    fprintf('  %-34s %14s %14s\n', '', sprintf('full (n=%d)', sum(f)), ...
        sprintf('aided (n=%d)', sum(a)));
    row = @(lbl, x) fprintf('  %-34s %14s %14s\n', lbl, ms(x(f)), ms(x(a)));
    fprintf('  %-34s %14d %14d\n', 'Female', ...
        sum(f & D.female), sum(a & D.female));
    row('Age, years, mean (SD)', D.age);
    fprintf('  %-34s %14s %14s\n', 'Age, years, range', ...
        sprintf('%d to %d', min(D.age(f)), max(D.age(f))), ...
        sprintf('%d to %d', min(D.age(a)), max(D.age(a))));
    row('PTA3, dB HL, mean (SD)', D.pta3);
    row('wPTA, dB HL, mean (SD)',  D.pta);
    row('qVCV percent correct, mean (SD)', D.pc);
    row('RHHI-S score, mean (SD)', D.hhi);
    T.n_full = sum(f); T.n_aided = sum(a);
end

%% ======================================================================
%  SECTION 2.2  the two pure-tone averages
%  ======================================================================

function S = sec22(D)
    head('SECTION 2.2', 'Audiometry');
    a = D.mAid;
    S.r = corr(D.pta(a), D.pta3(a));
    line('wPTA weights', sprintf('%.3f at 0.25 kHz, %.3f at 1.5, %.3f at 4, %.3f at 8', D.ptaw));
    line('r(wPTA, PTA3), aided cohort', sprintf('%.3f', S.r));
    % the workbook also stores a precomputed PTA3; it is not used
    d = D.pta3_col - D.pta3;
    S.ncol = sum(abs(d) > 0.5); S.maxcol = max(abs(d));
    line('workbook PTA3 column', sprintf(...
        'differs from mean(AC 1,2,4) by >0.5 dB in %d of %d ears, worst %.1f dB; thresholds used instead', ...
        S.ncol, numel(d), S.maxcol));
end

%% ======================================================================
%  SECTION 2.6  the outcome
%  ======================================================================

function S = sec26(D)
    head('SECTION 2.6', 'Outcome measure');
    y = D.ahab(D.mAid);
    S.mean = mean(y); S.sd = std(y); S.min = min(y); S.max = max(y);
    line('aided benefit', sprintf('mean %.2f dB, SD %.2f dB, range %.1f to %.1f', ...
        S.mean, S.sd, S.min, S.max));
end

%% ======================================================================
%  SECTION 3.2  the earlier model
%  ======================================================================

function S = sec32(D)
    % Manuscript section 3.1, third paragraph. The function name reflects an
    % earlier section numbering and is left alone because sec32_pred, which
    % figdata calls, is named to match it.
    head('SECTION 3.1', 'The previously reported model');
    a = D.mAid;
    pta = D.pta(a); drl = D.drl15(a); hhi = D.hhi(a);
    u = D.pptaU(a); y = D.ahab(a); pa = D.pptaA(a);
    n = numel(y);

    T = table(pta - mean(pta), drl - mean(drl), hhi - mean(hhi), pa, ...
        'VariableNames', {'pta','drl','hhi','ppta_a'});
    M = fitlm(T, 'ppta_a ~ 1 + pta*drl*hhi');
    S.r2_in = M.Rsquared.Ordinary;
    S.r2_adj = M.Rsquared.Adjusted;
    line('in-sample R-squared', sprintf('%.3f (adjusted %.3f), %d parameters', ...
        S.r2_in, S.r2_adj, M.NumCoefficients));

    % leave-one-out, with centring and the clamp recomputed inside each fold
    p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        Tt = table(pta(tr)-mean(pta(tr)), drl(tr)-mean(drl(tr)), hhi(tr)-mean(hhi(tr)), ...
            pa(tr), 'VariableNames', {'pta','drl','hhi','ppta_a'});
        f = fitlm(Tt, 'ppta_a ~ 1 + pta*drl*hhi');
        q = table(pta(i)-mean(pta(tr)), drl(i)-mean(drl(tr)), hhi(i)-mean(hhi(tr)), ...
            'VariableNames', {'pta','drl','hhi'});
        p(i) = min(max(u(i) - predict(f, q), min(y(tr))), max(y(tr)));
    end
    S.cv = score(p, y);
    show_score('leave-one-out', S.cv);
    pm = zeros(n,1);
    for i = 1:n, pm(i) = mean(y([1:i-1 i+1:n])); end
    S.mean_only = score(pm, y);
    % correlation is meaningless here: the leave-one-out mean moves opposite
    % to the held-out value by construction, so only RMSE and R-sq apply
    fprintf('  %-38s RMSE %.2f dB, MAE %.2f dB, R-sq(cv) %.3f\n', ...
        'cohort mean only:', S.mean_only.rmse, S.mean_only.mae, S.mean_only.r2);
    line('improvement over the cohort mean', sprintf('%.2f dB of RMSE', ...
        S.mean_only.rmse - S.cv.rmse));
end

%% ======================================================================
%  SECTION 3.3  shared measurement error
%  ======================================================================

function S = sec33(D)
    % Manuscript section 3.1, last paragraph. The name sec33 is from an earlier
    % numbering; the label is correct.
    head('SECTION 3.1', 'Predictors that share a measurement with the outcome');
    a = D.mAid;
    y = D.ahab(a); u = D.pptaU(a); rhl = u - D.pta(a);
    S.r_rhl = corr(rhl, y); S.r_u = corr(u, y);
    line('residual hearing loss vs benefit', sprintf('r = %+.3f', S.r_rhl));
    line('unaided pPTA vs benefit', sprintf('r = %+.3f', S.r_u));
    line('note', 'both contain the measured unaided pPTA, which is also in');
    line('', 'the outcome, so part of each association is shared error;');
    line('', 'predictors of this kind were excluded from the candidate set');
end

%% ======================================================================
%  TABLES 2 and 3  the selected model
%  ======================================================================

function [T2, T3] = tables23(D)
    head('TABLE 2', 'Coefficients of the selected model');
    a = D.mAid;
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);
    T = table(X(:,1), X(:,2), X(:,3), pa, 'VariableNames', {'wPTA','PTA3','PC','ppta_a'});
    M = fitlm(T, 'ppta_a ~ wPTA + PTA3 + PC');
    C = M.Coefficients;
    fprintf('  %-12s %10s %10s %8s %10s\n', 'Term', 'Estimate', 'SE', 't', 'p');
    nm = {'Intercept','wPTA','PTA3','PC'};
    for k = 1:4
        fprintf('  %-12s %10.3f %10.3f %8.3f %10.4f\n', nm{k}, ...
            C.Estimate(k), C.SE(k), C.tStat(k), C.pValue(k));
    end
    T2.R2 = M.Rsquared.Ordinary; T2.adj = M.Rsquared.Adjusted; T2.rmse = M.RMSE;
    T2.F = M.ModelFitVsNullModel.Fstat; T2.p = M.ModelFitVsNullModel.Pvalue;
    line('fit', sprintf('R-squared %.3f, adjusted %.3f, residual SE %.2f dB on %d df', ...
        T2.R2, T2.adj, T2.rmse, M.DFE));
    line('F test', sprintf('F(%d,%d) = %.1f, p = %.2g', M.NumCoefficients-1, M.DFE, T2.F, T2.p));
    T2.vif = vif(X);
    line('variance inflation', sprintf('%.2f, %.2f, %.2f', T2.vif));

    head('TABLE 3', 'Out-of-sample comparison');
    fprintf('  %-36s %6s %8s %8s %9s\n', 'Model or benchmark', 'r', 'RMSE', 'MAE', 'R-sq(cv)');
    n = numel(y);
    pm = zeros(n,1);
    for i = 1:n, pm(i) = mean(y([1:i-1 i+1:n])); end
    prt('Cohort mean only', score(pm, y), true);
    prt('wPTA x DR x RHHI-S (earlier)', sec32_quiet(D), false);
    T3.aud = score(loo(X(:,1:2), pa, u), y);
    prt('Audiogram only: wPTA + PTA3', T3.aud, false);
    T3.sel = score(loo(X, pa, u), y);
    prt('wPTA + PTA3 + PC (selected)', T3.sel, false);
    T3.nested = nested_cv(D);
    prt('Selection procedure, nested CV', T3.nested, false);
    fprintf('  %-36s %6.2f %8.2f %8s %9s\n', 'Measurement noise floor', ...
        sqrt(max(0,1-D.sd1^2/var(y))), D.sd1, '', '');
end

%% ======================================================================
%  WHAT THE TWO AUDIOGRAM SUMMARIES ARE DOING
%  ======================================================================

function S = sec_reparam(D)
% The selected model carries wPTA and PTA3 with opposite signs, and they
% correlate at 0.862, so the individual coefficients are hard to read. The
% contrast they form can be made explicit without changing the model at all:
%
%   level      = (wPTA + PTA3) / 2
%   difference =  wPTA - PTA3
%
% This is an exact linear reparameterization, an invertible change of basis
% on the same two columns, so the fitted values, the residuals, the in-sample
% R-squared and the leave-one-out score are identical to the last decimal.
% Only the coefficients and their standard errors change, and they change
% because level and difference are nearly uncorrelated where wPTA and PTA3
% are not. Reported here because in that basis the level term turns out to
% carry nothing, which the original basis hides.
%
% The reduced two-predictor model is reported but NOT adopted as the model of
% record. The exhaustive search of section 3.3 ran over the 16 candidate
% predictors, and the contrast wPTA - PTA3 was not among them, so calling the
% reduced model "selected" would misreport the procedure. Its accuracy here is
% a figure obtained after inspecting this sample. The next batch of aided ears
% can test it as a prespecified hypothesis.

    head('REPARAMETERIZATION', 'the audiogram pair as level and shape');
    a = D.mAid;
    pta = D.pta(a); pta3 = D.pta3(a); pc = D.pc(a);
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a); n = numel(y);
    lvl = (pta + pta3) / 2;
    dif = pta - pta3;
    S.n = n;
    S.r_pair = corr(pta, pta3);
    S.r_new  = corr(lvl, dif);
    line('r(wPTA, PTA3)', sprintf('%+.3f', S.r_pair));
    line('r(level, difference)', sprintf('%+.3f', S.r_new));
    line('difference wPTA - PTA3', sprintf('mean %.1f dB, SD %.1f, range %.1f to %.1f', ...
        mean(dif), std(dif), min(dif), max(dif)));

    % ---- the same fit in two bases ----------------------------------------
    S.old = ols(pa, [pta pta3 pc], {'Intercept','wPTA','PTA3','PC'}, ...
        'reported basis', vif([pta pta3 pc]));
    S.new = ols(pa, [lvl dif pc], {'Intercept','level','difference','PC'}, ...
        'level and shape basis', vif([lvl dif pc]));
    line('check, the fit is unchanged', sprintf(['residual SE %.4f vs %.4f dB, ' ...
        'R-squared %.4f vs %.4f'], S.old.se, S.new.se, S.old.r2, S.new.r2));

    % ---- what the difference term measures --------------------------------
    % Correlating it with each audiometric threshold says where in the
    % audiogram it lives, which is what makes it interpretable.
    AC = D.ac(a,:);
    fq = [250 500 750 1000 1500 2000 3000 4000 6000 8000];
    S.fq = fq; S.r_dif = nan(1,10); S.r_lvl = nan(1,10);
    for k = 1:10
        g = ~isnan(AC(:,k));
        S.r_dif(k) = corr(AC(g,k), dif(g));
        S.r_lvl(k) = corr(AC(g,k), lvl(g));
    end
    fprintf('\n  %-12s %10s %10s\n', 'threshold', 'r(diff)', 'r(level)');
    for k = 1:10
        fprintf('  %8d Hz %10.3f %10.3f\n', fq(k), S.r_dif(k), S.r_lvl(k));
    end
    S.r_slope = corr(AC(:,10) - AC(:,4), dif);
    line('r(difference, 8 kHz minus 1 kHz)', sprintf('%+.3f', S.r_slope));

    % The level term is inert in the model, which is not the same as being
    % unrelated to the outcome. On its own it is the better correlate of the
    % two; what it adds once the other two terms are present is the question.
    S.r_lvl_y = corr(lvl, pa); S.r_dif_y = corr(dif, pa);
    S.pr_lvl = partialcorr(lvl, pa, [dif pc]);
    S.pr_dif = partialcorr(dif, pa, [lvl pc]);
    line('r with the aided average', sprintf('level %+.3f, difference %+.3f', ...
        S.r_lvl_y, S.r_dif_y));
    line('partial r, the other two held fixed', sprintf('level %+.3f, difference %+.3f', ...
        S.pr_lvl, S.pr_dif));

    % ---- how stable each term is at n = 40 --------------------------------
    % The standard errors above assume the model; a bootstrap over ears does
    % not, and at n = 40 the two can disagree. Resampling ears is the right
    % unit because ears are what a larger study would add.
    rng(7);
    B = 5000; bb = nan(B,3); sg = nan(B,3);
    tcrit = tinv(0.975, n - 4);
    for b = 1:B
        j = randi(n, n, 1);
        A = [ones(n,1) lvl(j) dif(j) pc(j)];
        if (rank(A) < 4), continue; end
        c = A \ pa(j); r = pa(j) - A*c;
        se = sqrt(diag((sum(r.^2)/(n-4)) * inv(A'*A)));
        bb(b,:) = c(2:4)'; sg(b,:) = (abs(c(2:4)./se(2:4)) > tcrit)';
    end
    nm = {'level','difference','PC'};
    S.bsd = nan(1,3); S.bci = nan(3,2); S.bsig = nan(1,3);
    fprintf('\n  %-12s %9s %9s %9s %10s %8s\n', 'term', 'mean', 'SD', 'lo 2.5%', 'hi 97.5%', 'p<.05');
    for k = 1:3
        v = bb(~isnan(bb(:,k)),k); q = quantile(v, [0.025 0.975]);
        S.bsd(k) = std(v); S.bci(k,:) = q; S.bsig(k) = mean(sg(~isnan(sg(:,k)),k));
        fprintf('  %-12s %9.3f %9.3f %9.3f %10.3f %7.0f%%\n', ...
            nm{k}, mean(v), std(v), q(1), q(2), 100*S.bsig(k));
    end
    line('bootstrap resamples', sprintf('%d, over ears', B));

    % ---- dropping the inert term ------------------------------------------
    S.red = ols(pa, [dif pc], {'Intercept','difference','PC'}, ...
        'level term dropped', vif([dif pc]));
    S.cv_full = score(loo([pta pta3 pc], pa, u), y);
    S.cv_red  = score(loo([dif pc],      pa, u), y);
    fprintf('\n  %-34s %4s %7s %8s %9s %9s\n', 'model', 'np', 'r', 'RMSE', 'adj R2', 'R-sq(cv)');
    fprintf('  %-34s %4d %7.3f %8.2f %9.3f %9.3f\n', 'wPTA + PTA3 + PC (of record)', ...
        4, S.cv_full.r, S.cv_full.rmse, S.old.adj, S.cv_full.r2);
    fprintf('  %-34s %4d %7.3f %8.2f %9.3f %9.3f\n', 'difference + PC (reduced)', ...
        3, S.cv_red.r, S.cv_red.rmse, S.red.adj, S.cv_red.r2);
    line('signature', sprintf(['adjusted R-squared falls %.3f while the ' ...
        'out-of-sample figure rises %.3f,'], S.old.adj - S.red.adj, ...
        S.cv_red.r2 - S.cv_full.r2));
    line('', 'which is what removing an unstable parameter looks like');
    line('not adopted', 'the contrast was not in the candidate set, so this is');
    line('', 'a post hoc figure; the next ears can test it prespecified');
end

function S = ols(tg, X, nm, lbl, v)
% Print one fitted model, and return what the manuscript quotes from it.
    n = numel(tg); q = size(X,2) + 1;
    A = [ones(n,1) X];
    b = A \ tg; r = tg - A*b;
    s2 = sum(r.^2) / (n - q);
    se = sqrt(diag(s2 * inv(A'*A)));
    t = b ./ se; pv = 2 * (1 - tcdf(abs(t), n - q));
    S.b = b(:)'; S.se = sqrt(s2); S.p = pv(:)';
    S.r2 = 1 - sum(r.^2) / sum((tg - mean(tg)).^2);
    S.adj = 1 - (1 - S.r2) * (n - 1) / (n - q);
    S.vif = v;
    fprintf('\n  %s\n', lbl);
    fprintf('  %-12s %10s %10s %8s %10s\n', 'Term', 'Estimate', 'SE', 't', 'p');
    for k = 1:q
        fprintf('  %-12s %10.3f %10.3f %8.3f %10.4f\n', nm{k}, b(k), se(k), t(k), pv(k));
    end
    line('fit', sprintf('R-squared %.3f, adjusted %.3f, residual SE %.2f dB on %d df', ...
        S.r2, S.adj, S.se, n - q));
    line('variance inflation', strtrim(sprintf('%.2f ', v)));
end

%% ======================================================================
%  ALTERNATIVE REPRESENTATIONS AND MODEL FORMS
%  ======================================================================

function S = sec_alternatives(D)
% Two ways of trying to extract more from the same data, both of which
% make cross-validated accuracy worse. Reported because they bound how
% much is left in this dataset.
    head('ALTERNATIVES', 'richer predictors and a bounded model form');
    a = D.mAid; s = find(a);
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a); n = numel(y);
    S.base = sc(loo(X, pa, u), y);
    fprintf('  %-46s %7s %8s\n', 'model', 'RMSE', 'R-sq(cv)');
    fprintf('  %-46s %7.2f %8.3f\n', 'wPTA + PTA3 + PC', S.base.rmse, S.base.r2);

    % (a0) the fitted wPTA weights dropped entirely, in favor of one raw
    %      high-frequency threshold. wPTA's weights were optimized on this
    %      cohort (section 2.2), so these rows are what the result looks
    %      like with no fitted audiogram summary in it at all. Section 3.7
    %      quotes them.
    S.raw = [];
    for kf = [10 9]                     % 8 kHz and 6 kHz in D.ac
        v = sc(loo([D.ac(a,kf) D.pc(a)], pa, u), y);
        fprintf('  %-46s %7.2f %8.3f\n', ...
            sprintf('  %g kHz threshold + PC, no fitted weights', D.frq(kf)/1000), ...
            v.rmse, v.r2);
        S.raw(end+1,:) = [D.frq(kf) v.rmse v.r2];
    end

    % (a) principal components of the whole confusion matrix, in place of
    %     the single percent-correct summary
    C = zeros(n, 110);
    for i = 1:n
        m = squeeze(D.ccm(s(i),:,:));
        C(i,:) = reshape(m ./ max(sum(m,2), eps), 1, []);
    end
    C = C(:, std(C) > 1e-6);
    S.npc = [];
    for np = [2 3 5]
        p = zeros(n,1);
        for i = 1:n
            tr = [1:i-1 i+1:n];
            [co, scr, ~, ~, ~, mu] = pca(C(tr,:), 'NumComponents', np);
            b = [ones(n-1,1) X(tr,:) scr] \ pa(tr);
            p(i) = u(i) - [1 X(i,:) (C(i,:)-mu)*co] * b;
        end
        v = sc(p, y);
        fprintf('  %-46s %7.2f %8.3f\n', ...
            sprintf('  plus %d principal components of the matrix', np), v.rmse, v.r2);
        S.npc(end+1,:) = [np v.rmse v.r2];
    end

    % (b) a bounded target: the share of the available headroom recovered,
    %     which cannot exceed one, rather than a shift in decibels
    h = max(5, u - 10);
    f = y ./ h;
    p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        b = [ones(n-1,1) X(tr,:)] \ f(tr);
        p(i) = h(i) * ([1 X(i,:)] * b);
    end
    S.bounded = sc(p, y);
    fprintf('  %-46s %7.2f %8.3f\n', '  benefit as a share of available headroom', ...
        S.bounded.rmse, S.bounded.r2);
    line('conclusion', 'neither representation improves on percent correct');
end

function v = sc(p, y)
    v.rmse = rms(p - y);
    v.r2 = 1 - sum((p - y).^2) / sum((y - mean(y)).^2);
end

%% ======================================================================
%  HOW CLOSELY THE AIDED CONDITION MATCHED ITS PRESCRIPTION
%  ======================================================================

function S = sec_fitting(D)
% Variation in fitting quality is a source of outcome variance that no
% pre-fitting predictor can capture. It is bounded here by how closely the
% laboratory fittings matched their own NAL-NL2 targets.
%
% The workbook is laid out as blocks of seven frequencies, each introduced
% by a label cell ("Target", "Lab") in the first row, with the frequencies
% themselves on the row that also carries "SubID". Both are located here
% rather than assumed, so a re-exported file either works or fails loudly.
    S = struct('ok', false);
    head('FITTING ACCURACY', 'measured aided output against NAL-NL2 target');
    fn = fullfile('..', 'Data', 'qVCV_HAfit.xlsx');
    if (~isfile(fn))
        line('skipped', 'needs Data/qVCV_HAfit.xlsx');
        return
    end
    sh = sheetnames(fn);
    use = sh(1);
    if (any(sh == "65")), use = "65"; end
    T = readtable(fn, 'Sheet', use, 'VariableNamingRule', 'preserve', ...
        'ReadVariableNames', false);
    C = table2cell(T);
    txt = strings(size(C));
    for a = 1:numel(C)
        if (ischar(C{a}) || isstring(C{a})), txt(a) = string(C{a}); end
    end
    hdr = find(any(strcmpi(txt, "SubID"), 2), 1);          % frequency row
    if (isempty(hdr)), line('skipped', 'no SubID row found'); return; end
    ctgt = block(txt, "Target"); clab = block(txt, "Lab");
    if (isempty(ctgt) || isempty(clab))
        line('skipped', 'Target or Lab block not found'); return
    end
    fq = cellfun(@tonum, C(hdr, ctgt));
    line('sheet', sprintf('%s, target block at columns %d-%d', use, ctgt(1), ctgt(end)));
    line('frequencies', sprintf('%g ', fq));
    if (~isequal(cellfun(@tonum, C(hdr, clab)), fq))
        line('skipped', 'Target and Lab blocks cover different frequencies'); return
    end

    id = strings(size(C,1), 1);
    for a = 1:size(C,1), id(a) = txt(a,1); end
    k = startsWith(id, "HL") | startsWith(id, "NH");
    tgt = cellfun(@tonum, C(k, ctgt));
    lab = cellfun(@tonum, C(k, clab));
    [tf, loc] = ismember(id(k), D.id);
    S.n = sum(tf); S.n_aided = sum(D.mAid(loc(tf)));
    line('ears with targets', sprintf('%d, of which %d are in the aided cohort of %d', ...
        S.n, S.n_aided, sum(D.mAid)));
    q = ~isnan(tgt) & ~isnan(lab);
    d = lab(q) - tgt(q);
    S.n_pts = sum(q(:)); S.bias = mean(d); S.sd = std(d);
    S.within5 = mean(abs(d) <= 5); S.beyond10 = mean(abs(d) > 10);
    % Ears actually behind the deviation statistics: a target alone contributes
    % nothing, so this is smaller than S.n (ears with any target) whenever a
    % laboratory measurement is missing. Section 4.5 quotes THIS count.
    S.n_dev = sum(any(q, 2));
    line('deviation from target', sprintf('%d ear-frequencies from %d ears, mean %+.1f dB, SD %.1f dB', ...
        S.n_pts, S.n_dev, S.bias, S.sd));
    line('within 5 dB of target', sprintf('%.0f%%', 100*S.within5));
    line('beyond 10 dB of target', sprintf('%.0f%%', 100*S.beyond10));
    % PRESPECIFICATION section 8.5 asks for these to be compared with what the
    % text says, not merely reprinted beside it, so the sentence is read back
    % out of the manuscript and the five numbers are checked one by one.
    S.quoted = local_quoted('HAB_prediction.md');
    if (isempty(S.quoted))
        line('manuscript text', sprintf(['section 4.5 should quote n=%d ears, %d ear-frequencies, ' ...
            'SD %.1f dB, %.0f%% within 5 dB, %.0f%% beyond 10 (source not readable)'], ...
            S.n_dev, S.n_pts, S.sd, 100*S.within5, 100*S.beyond10));
    else
        got = [S.n_dev S.n_pts S.sd 100*S.within5 100*S.beyond10];
        bad = find(abs(got - S.quoted) > [0 0 0.05 0.5 0.5]);
        nm  = {'ears', 'ear-frequencies', 'SD', 'within 5 dB', 'beyond 10 dB'};
        if (isempty(bad))
            line('manuscript text', sprintf(['section 4.5 agrees: %d ears, %d ear-frequencies, ' ...
                'SD %.1f dB, %.0f%% within 5 dB, %.0f%% beyond 10'], got));
        else
            for b = bad
                line('MANUSCRIPT DIFFERS', sprintf('%s: text says %g, script says %g', ...
                    nm{b}, S.quoted(b), got(b)));
            end
        end
    end

    % kept for sec_fitvar, which asks whether any of this predicts the residual
    S.ids = id(k); S.tgt = tgt; S.lab = lab; S.fq = fq(:)';
    cthr = block(txt, "Threshold (SPL)");
    S.thr = [];
    if (~isempty(cthr) && isequal(cellfun(@tonum, C(hdr, cthr)), fq))
        S.thr = cellfun(@tonum, C(k, cthr));
    end
    cper = block(txt, "Personal");
    S.per = [];
    if (~isempty(cper) && isequal(cellfun(@tonum, C(hdr, cper)), fq))
        S.per = cellfun(@tonum, C(k, cper));
    end
    S.sii = sii_column(fn, use, S.ids);
    S.ok = true;
end

function v = sii_column(fn, use, ids)
% The SII label sits in a numeric column, so it survives only as a variable
% name. Absent or unreadable, the SII rows of sec_fitvar are simply skipped.
    v = nan(numel(ids), 1);
    try
        T = readtable(fn, 'Sheet', use, 'VariableNamingRule', 'preserve');
        j = find(strcmpi(string(T.Properties.VariableNames), 'SII'), 1);
        if (isempty(j)), return; end
        [tf, loc] = ismember(ids, string(T{:,1}));
        c = T{:,j};
        v(tf) = c(loc(tf));
    catch
    end
end

function c = block(txt, name)
% Columns of the seven-frequency block introduced by a label cell.
    [~, col] = find(strcmpi(txt, name), 1);
    if (isempty(col)), c = []; else, c = col + (1:7); end
end

function v = tonum(x)
    if (isnumeric(x)), v = x; elseif (isempty(x)), v = NaN; else, v = str2double(x); end
    if (isempty(v)), v = NaN; end
end

%% ======================================================================
%  SAMPLING-NOISE LOWER BOUND ON PREDICTION ACCURACY
%  ======================================================================

function S = sec_bootstrap(D)
% How much of the prediction error is unavoidable because the outcome is
% estimated from a finite number of trials?
%
% The pPTA is a deterministic function of the confusion matrix, computed by
% predict_pta below, which is the derivation used to build benefit.mat
% (qVCV_analysis/Summarize.m, coefficients in mnr_vcv_pta.mat). Resampling
% trials from each ear's own matrix therefore gives the sampling error of
% the pPTA directly.
%
% This is a LOWER bound on test-retest error. It captures trial sampling
% only. Attention, fatigue and re-seating the device between sessions add
% variance that no resampling of one session can show.
    S = struct('ok', false);
    dir1 = fullfile('..','qVCV_analysis');
    f1 = fullfile(dir1,'QVC_perf.mat'); f2 = fullfile(dir1,'mnr_vcv_pta.mat');
    head('SAMPLING-NOISE BOUND', 'lower bound on the error of any model');
    if (~isfile(f1) || ~isfile(f2))
        line('skipped', 'needs QVC_perf.mat and mnr_vcv_pta.mat from qVCV_analysis');
        return
    end
    P = load(f1, 'ccms'); M = load(f2, 'B', 'C', 'ca');
    B = load('benefit.mat', 'il', 'iul');
    S.ntr_u = mean(sum(P.ccms(B.iul,:,:), [2 3]));
    S.ntr_a = mean(sum(P.ccms(B.il ,:,:), [2 3]));
    line('trials behind each estimate', sprintf('%g unaided, %g aided', S.ntr_u, S.ntr_a));

    rng(11); R = 400;
    sd = zeros(1,2); sets = {B.iul, B.il}; nms = {'unaided','aided'};
    for g = 1:2
        C0 = P.ccms(sets{g},:,:); n1 = size(C0,1); Z = zeros(n1,R);
        for r = 1:R
            sim = zeros(size(C0));
            for i = 1:n1
                for c = 1:10
                    q = squeeze(C0(i,c,:)); t = sum(q);
                    if (t > 0), sim(i,c,:) = mnrnd(round(t), q/t); end
                end
            end
            Z(:,r) = predict_pta(sim, M.ca, M.B, M.C);
        end
        sd(g) = mean(std(Z, 0, 2), 'omitnan');
        line(sprintf('sampling SD, %s pPTA', nms{g}), sprintf('%.2f dB', sd(g)));
    end
    y = D.ahab(D.mAid);
    S.sd_u = sd(1); S.sd_a = sd(2); S.sd_ben = hypot(sd(1), sd(2));
    S.frac = (sd(1)^2 + sd(2)^2) / var(y);
    line('sampling SD in benefit', sprintf('%.2f dB, %.0f%% of the observed variance', ...
        S.sd_ben, 100*S.frac));
    % the reported models subtract a MEASURED unaided value, so that error
    % cancels in the residual and the binding term is the aided one
    S.floor = sd(2);
    line('lower bound for this formulation', sprintf('RMSE >= %.2f dB', S.floor));
    X = [D.pta(D.mAid) D.pta3(D.mAid) D.pc(D.mAid)];
    e = rms(loo(X, D.pptaA(D.mAid), D.pptaU(D.mAid)) - y);
    line('achieved', sprintf('RMSE %.2f dB, so at most %.0f%% of the error variance', e, ...
        100*S.floor^2/e^2));
    line('', 'is attributable to trial sampling; the rest is model error');
    S.achieved = e; S.ok = true;
end

function A = predict_pta(ccms, ca, B, C)
% Reproduced from qVCV_analysis/Summarize.m so that this file stands alone.
    [n1, n2, n3] = size(ccms);
    X = reshape(norm_ccm(ccms), n1, n2*n3);
    A = mnr_val(B, X*C) * ca;
end

function ccms = norm_ccm(ccms)
    for k = 1:size(ccms,1)
        t = sum(sum(ccms(k,:,:)));
        if (t > 0), ccms(k,:,:) = ccms(k,:,:) * 100 / t; end
    end
end

function phat = mnr_val(B, X)
    n = size(B,2);
    z = [ones(size(X,1),1) X] * B;
    p = 1 ./ (1 + exp(-z));
    phat = 1;
    for k = 1:n
        pk = p(:,k);
        phat = [pk (1-pk).*phat]; %#ok<AGROW>
    end
end

%% ======================================================================
%  HEADROOM: WHAT MORE EARS, AND A REPEATED OUTCOME, WOULD BUY
%  ======================================================================

function S = sec_headroom(D, boot)
% Three separate questions, answered on the 40 aided ears.
%
%   1. What is actually being regressed. The models fit the aided pPTA and
%      then subtract a MEASURED unaided value, so the residuals of the
%      benefit model and of the aided-pPTA model are identical and only the
%      denominator of R2 differs. Reporting benefit alone understates the
%      fit without being wrong.
%   2. Whether the model is limited by its predictors or by having 40 ears.
%      A learning curve over random subsamples answers this. If it is still
%      climbing at n=40, sample size binds.
%   3. What averaging repeated aided blocks would buy. This treats trial
%      sampling WITHIN a session, which is the only component the bootstrap
%      can see. It is NOT an answer to the across-session retest question
%      in section 4.5: if the across-session SD is much larger than the
%      sampling SD, repetition buys correspondingly more.
    S = struct('ok', false);
    head('HEADROOM', 'what more ears, and a repeated outcome, would buy');
    a = D.mAid; n = sum(a);
    y = D.ahab(a); pu = D.pptaU(a); pa = D.pptaA(a);
    X = [D.pta(a) D.pta3(a) D.pc(a)];

    % ---- 1. the quantity actually fitted -----------------------------------
    pA = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        b = [ones(n-1,1) X(tr,:)] \ pa(tr);
        pA(i) = [1 X(i,:)] * b;
    end
    S.target = score(pA, pa);
    S.ben = score(loo(X, pa, pu), y);
    line('aided pPTA, LOO', sprintf('r %.2f, R2 %.3f, RMSE %.2f dB, over a %.0f to %.0f dB range', ...
        S.target.r, S.target.r2, S.target.rmse, min(pa), max(pa)));
    line('benefit, same model', sprintf('r %.2f, R2 %.3f, RMSE %.2f dB', ...
        S.ben.r, S.ben.r2, S.ben.rmse));
    line('', 'identical residuals; the lower R2 is a denominator effect, not a worse fit');

    % ---- 2. learning curve -------------------------------------------------
    rng(7); ns = [16 20 24 28 32 36 40]; R2 = zeros(size(ns)); nrep = 400;
    for q = 1:numel(ns)
        v = zeros(nrep,1);
        for t = 1:nrep
            k = randperm(n, ns(q));
            p = loo(X(k,:), pa(k), pu(k));
            v(t) = 1 - sum((p - y(k)).^2) / sum((y(k) - mean(y(k))).^2);
        end
        R2(q) = mean(v);
    end
    G = [ones(numel(ns),1) 1./ns(:)];
    b = G \ R2(:);
    S.ns = ns; S.R2n = R2; S.A = b(1); S.B = -b(2);
    S.resid = rms(R2(:) - G*b);
    line('subsample R2', sprintf('%.3f ', R2));
    line('at n', sprintf('%d ', ns));
    line('learning curve', sprintf('R2(n) = %.3f - %.2f/n, fits n=%d to %d to rms %.4f', ...
        S.A, S.B, ns(1), ns(end), S.resid));
    S.proj = [];
    for m = [40 60 80 120]      % n=40 included so the fitted value can be
        r2 = S.A - S.B/m;       % compared with the measured 0.277 above
        pi95 = 1.96*sqrt((1-r2)*var(y));
        S.proj = [S.proj; m r2 pi95];
        line(sprintf('projected at n=%d', m), sprintf('R2 %.3f, 95%% interval +/-%.1f dB', r2, pi95));
    end
    S.pi_inf = 1.96*sqrt((1-S.A)*var(y));
    line('at the asymptote', sprintf('R2 %.3f, 95%% interval +/-%.1f dB', S.A, S.pi_inf));
    line('', 'the 1/n form is an assumption; an in-range fit does not validate extrapolation');

    % How much of the curve's shape comes from the smallest subsamples. They
    % carry the most leverage, lying furthest from zero in 1/n, and they are
    % the least trustworthy, because leave-one-out at 16 ears is both noisy
    % and biased toward pessimism. Refitting on progressively fewer of them
    % moves the asymptote and barely moves the 80-ear projection, which is why
    % the projection is the figure to quote and the asymptote carries a range.
    S.sens = [];
    for lo = ns
        m = (ns >= lo);
        if (sum(m) < 3), break; end
        Gm = [ones(sum(m),1) 1./ns(m)'];
        bm = Gm \ R2(m)';
        S.sens = [S.sens; lo sum(m) bm(1) -bm(2) rms(R2(m)'-Gm*bm) ...
                  bm(1)+bm(2)/80 1.96*sqrt((1-bm(1))*var(y))];
    end
    fprintf('\n  %-22s %4s %8s %7s %8s %9s %9s\n', ...
        'learning curve fitted on', 'pts', 'A', 'B', 'rms', 'R2(80)', '+/-dB inf');
    for j = 1:size(S.sens,1)
        fprintf('  %-22s %4d %8.3f %7.2f %8.4f %9.3f %9.1f\n', ...
            sprintf('  n >= %d', S.sens(j,1)), S.sens(j,2:7));
    end
    line('reading', sprintf('the 80-ear projection spans %.3f to %.3f over these refits,', ...
        min(S.sens(:,6)), max(S.sens(:,6))));
    line('', sprintf('the asymptote %.2f to %.2f, so quote the projection', ...
        min(S.sens(:,3)), max(S.sens(:,3))));

    % ---- 3. what repeated aided blocks would buy ---------------------------
    if (~isstruct(boot) || ~isfield(boot, 'ok') || ~boot.ok)
        line('repetition', 'skipped, needs the sampling SD from the bootstrap section');
        S.ok = true; return
    end
    sg = boot.sd_a; su = boot.sd_u;
    mdl = sqrt(max(0, S.ben.rmse^2 - sg^2));
    vt = var(y) - (su^2 + sg^2);   % the MEASURED noise in benefit, as used in
    S.sg = sg; S.su = su;          % section 3.5; su is not sg/sqrt(2) because
    S.model_only = mdl;            % the pPTA mapping is not linear in trials
    S.var_true = vt;
    line('error decomposition', sprintf(['RMSE %.2f dB = model %.2f dB with aided sampling %.2f dB, ' ...
        'so sampling is %.0f%% of the error variance'], S.ben.rmse, mdl, sg, 100*sg^2/S.ben.rmse^2));
    line('signal in the outcome', sprintf('var(true benefit) %.1f of %.1f dB^2 observed, %.0f%% signal', ...
        vt, var(y), 100*vt/var(y)));
    S.rep = [];
    cn = n / (n - 1);          % the R2 convention used everywhere else here,
    for k = 1:4                % so that k=1 returns the reported figure
        rn = sqrt(mdl^2 + sg^2/k);
        r2k = 1 - cn * rn^2 / (vt + su^2 + sg^2/k);
        S.rep = [S.rep; k rn r2k];
        line(sprintf('aided blocks k=%d', k), sprintf('RMSE %.2f dB, R2 %.3f', rn, r2k));
    end
    line('ceiling from repetition', sprintf('+%.3f R2 at k=4, against +%.3f from n=40 to n=80', ...
        S.rep(4,3) - S.rep(1,3), (S.A - S.B/80) - (S.A - S.B/40)));
    line('', 'within-session sampling only; see the note at the top of sec_headroom');
    S.ok = true;
end

%% ======================================================================
%  FITTING VARIABILITY AS A PREDICTOR
%  ======================================================================

function v = local_quoted(mdfile)
% The five fitting-accuracy figures as section 4.5 states them, or [] if the
% sentence cannot be found. Read from the markdown so the check fails loudly
% when the text and the script drift apart.
    v = [];
    if (exist(mdfile, 'file') ~= 2), return; end
    t = fileread(mdfile);
    a = regexp(t, ['For the (\d+) ears with both a prescriptive target and a ' ...
        'laboratory measurement on record, (\d+) ear-frequencies'], 'tokens', 'once');
    b = regexp(t, ['standard deviation of ([\d.]+) dB, falling within 5 dB of target at ' ...
        '(\d+)% of ear-frequencies and beyond 10 dB at (\d+)%'], 'tokens', 'once');
    if (isempty(a) || isempty(b)), return; end
    v = [str2double(a{1}) str2double(a{2}) str2double(b{1}) str2double(b{2}) str2double(b{3})];
end

function S = sec_owndev(D, F)
% EXPLORATORY, not prespecified, and not in PRESPECIFICATION.md.
%
% sec_labper reports that the laboratory fitting gave no better consonant
% recognition than the device the participant walked in with. The Personal
% block of the fitting workbook says why that is not the reassuring result it
% looks like: those devices sat far below the same prescriptive target the
% laboratory fittings were verified against. This asks the obvious follow-up,
% whether the ears whose own aid sat furthest below target are the ears the
% laboratory fitting helped most.
%
% It cannot separate acclimatization from a measure that saturates, and at
% this n it settles nothing. It is reported because section 4.5 now argues
% from the size of the fitting deviation, and the own-aid condition is the
% only place in these data where that deviation is large.
    S = struct('ok', false);
    head('OWN-AID DEVIATION AGAINST THE LABORATORY ADVANTAGE', 'exploratory, not prespecified');
    if (~isstruct(F) || ~isfield(F,'ok') || ~F.ok || ~isfield(F,'per') || isempty(F.per))
        line('skipped', 'needs the Personal block of Data/qVCV_HAfit.xlsx'); return
    end
    kf = ismember(F.fq, [1000 2000 4000]);
    if (~any(kf)), line('skipped', 'no 1, 2 or 4 kHz column'); return; end

    q = D.aided & D.ownaid;
    [tf, loc] = ismember(D.id(q), F.ids);
    if (sum(tf) < 8), line('skipped', sprintf('only %d matched ears', sum(tf))); return; end
    j = loc(tf);
    adv = D.pptaP(q) - D.pptaA(q);          % + means the laboratory fitting helped
    adv = adv(tf);

    eP = F.per(j,kf) - F.tgt(j,kf);
    eL = F.lab(j,kf) - F.tgt(j,kf);
    S.aP = mean(abs(eP), 2, 'omitnan');  S.sP = mean(eP, 2, 'omitnan');
    S.aL = mean(abs(eL), 2, 'omitnan');  S.sL = mean(eL, 2, 'omitnan');

    b = isfinite(S.aP) & isfinite(S.aL);
    S.nboth = sum(b);
    line('ears with both devices measured', sprintf('%d of the %d with both conditions', S.nboth, sum(q)));
    line('absolute deviation from target', sprintf('own aid %.1f dB, laboratory %.1f dB', ...
        mean(S.aP(b)), mean(S.aL(b))));
    line('signed deviation from target', sprintf('own aid %+.1f dB, laboratory %+.1f dB', ...
        mean(S.sP(b)), mean(S.sL(b))));
    line('own aid the closer of the two', sprintf('%d of %d ears', sum(S.aP(b) < S.aL(b)), S.nboth));

    S.r = struct;
    [S.r.abs,  S.r.pabs ] = cor(S.aP, adv);
    [S.r.sgn,  S.r.psgn ] = cor(S.sP, adv);
    [S.r.xtra, S.r.pxtra] = cor(S.aP - S.aL, adv);
    line('vs own-aid absolute deviation', pr(S.r.abs,  S.r.pabs,  S.aP, adv));
    line('vs own-aid signed deviation',   pr(S.r.sgn,  S.r.psgn,  S.sP, adv));
    line('vs the extra deviation it carried', pr(S.r.xtra, S.r.pxtra, S.aP - S.aL, adv));
    line('reading', 'all in the direction under-amplification predicts, none significant');

    % Same rule as sec_fitting: the figures section 4.5 quotes are read back out
    % of the manuscript and compared, not reprinted beside it.
    S.quoted = local_quoted_own('HAB_prediction.md');
    got = [mean(S.aP(b)) mean(S.aL(b)) mean(S.sP(b)) mean(S.sL(b)) ...
           sum(S.aP(b) < S.aL(b)) S.nboth S.r.sgn S.r.psgn S.r.abs S.r.pabs ...
           sum(isfinite(S.sP) & isfinite(adv))];
    nm = {'own absolute deviation','laboratory absolute deviation', ...
          'own signed deviation','laboratory signed deviation','own aid closer', ...
          'ears with both','r signed','p signed','r absolute','p absolute','ears correlated'};
    tol = [0.05 0.05 0.05 0.05 0 0 0.005 0.0005 0.005 0.0005 0];
    if (isempty(S.quoted))
        line('manuscript text', 'section 4.5 source not readable');
    else
        bad = find(abs(got - S.quoted) > tol);
        if (isempty(bad))
            line('manuscript text', sprintf(['section 4.5 agrees on all %d own-aid ' ...
                'figures'], numel(got)));
        else
            for q = bad
                line('MANUSCRIPT DIFFERS', sprintf('%s: text says %g, script says %g', ...
                    nm{q}, S.quoted(q), got(q)));
            end
        end
    end
    S.ok = true;
end

function v = local_quoted_fml(mdfile)
% The three figures of the formula-subgroup sentence in section 4.5, read back
% out of the prose so that a number edited in one place and not the other is
% caught rather than trusted.
    v = [];
    if (~isfile(mdfile)), return; end
    t = fileread(mdfile);
    pat = ['within the (\d+) ears verified against NAL-NL1 targets the ' ...
           'correlation is (-?\d*\.?\d+) with the model refitted on them, ' ...
           'against (-?\d*\.?\d+) pooled'];
    g = regexp(t, pat, 'tokens', 'once');
    if (numel(g) == 3), v = cellfun(@str2double, g); end
end

function v = local_quoted_own(mdfile)
% The eleven own-aid figures as section 4.5 states them, or [] if the sentences
% cannot be found. Same purpose as local_quoted: fail loudly on drift.
    v = [];
    if (exist(mdfile, 'file') ~= 2), return; end
    t = fileread(mdfile);
    a = regexp(t, ['On the (\d+) ears with both devices measured, the own aid deviated ' ...
        'from target by ([\d.]+) dB at 1, 2 and 4 kHz against ([\d.]+) dB'], 'tokens', 'once');
    b = regexp(t, '([\d.]+) dB below target against ([\d.]+) dB', 'tokens', 'once');
    c = regexp(t, 'the closer of the two in (\d+) ear of the (\d+)', 'tokens', 'once');
    d = regexp(t, ['Across the (\d+) ears with an own-aid measurement.{0,200}?a correlation ' ...
        'of (-[\d.]+) with the signed deviation \(p ([\d.]+)\) and \+([\d.]+) with its ' ...
        'absolute value \(p ([\d.]+)\)'], 'tokens', 'once');
    if (isempty(a) || isempty(b) || isempty(c) || isempty(d)), return; end
    g = @(x) str2double(x);
    v = [g(a{2}) g(a{3}) -g(b{1}) -g(b{2}) g(c{1}) g(a{1}) ...
         g(d{2}) g(d{3}) g(d{4}) g(d{5}) g(d{1})];
end

function [r, p] = cor(x, y)
    k = isfinite(x) & isfinite(y);
    if (sum(k) < 5), r = nan; p = nan; return; end
    [r, p] = corr(x(k), y(k));
end

function t = pr(r, p, x, y)
    t = sprintf('r %+.2f, p %.3f, %d ears', r, p, sum(isfinite(x) & isfinite(y)));
end

function S = sec_fitvar(D, F)
% Does knowing how well the aid was actually fitted improve the prediction?
%
% Everything used here is measured AFTER the fitting, so none of it is
% available before a decision and none of it belongs in a pre-fitting model.
% The purpose is diagnostic. If the residual of the pre-fitting model
% tracked the quality of the fitting, the unexplained variance would be
% fitting-side and no pre-fitting test could ever reach it. Section 4.5
% argues that the fitting cannot account for the residual from the SIZE of
% the fitting deviation. This tests the same claim directly.
    S = struct('ok', false);
    head('FITTING VARIABILITY AS A PREDICTOR', 'post-fitting measures against the residual');
    if (~isstruct(F) || ~isfield(F, 'ok') || ~F.ok || ~isfield(F, 'lab') || isempty(F.lab))
        line('skipped', 'needs the Target and Lab blocks from Data/qVCV_HAfit.xlsx');
        return
    end
    a = find(D.mAid);
    [tf, loc] = ismember(D.id(a), F.ids);
    k = find(tf); j = loc(tf);
    if (numel(k) < 12)
        line('skipped', sprintf('only %d matched ears', numel(k))); return
    end
    line('matched ears', sprintf('%d of the %d aided', numel(k), numel(a)));

    y = D.ahab(a); pu = D.pptaU(a); pa = D.pptaA(a);
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    ys = y(k); pus = pu(k); pas = pa(k); Xs = X(k,:);

    kf = ismember(F.fq, [1000 2000 4000]);
    if (~any(kf)), line('skipped', 'no 1, 2 or 4 kHz column'); return; end
    err  = F.lab(j,:) - F.tgt(j,:);
    mERR = mean(err(:,kf), 2, 'omitnan');
    aERR = mean(abs(err(:,kf)), 2, 'omitnan');
    sii  = F.sii(j);
    if (isempty(F.thr)), mSL = nan(numel(k),1);
    else, mSL = mean(F.lab(j,kf) - F.thr(j,kf), 2, 'omitnan'); end

    % The added measures are not all available on the same ears, so each
    % addition is scored against the pre-fitting model REFITTED ON ITS OWN
    % ears. PRESPECIFICATION section 8.3 turns on whether an addition raises
    % cross-validated R-squared, and an unmatched baseline cannot answer that.
    cs = { 'pre-fitting: wPTA, PTA3, PC',          Xs,          false
           'aided SII alone',                     sii,          false
           'aided sensation level, 1 to 4 kHz',   mSL,          false
           'pre-fitting + SII',                   [Xs sii],     true
           'pre-fitting + sensation level',       [Xs mSL],     true
           'pre-fitting + deviation from target', [Xs mERR],    true
           'pre-fitting + absolute deviation',    [Xs aERR],    true };
    fprintf('  %-38s %8s %8s %8s %6s %9s %7s\n', 'predictors of aided pPTA', ...
            'RMSE', 'R2', 'r', 'n', 'base R2', 'change');
    S.rows = {}; S.gain = {};
    for c = 1:size(cs,1)
        Z = cs{c,2};
        if (all(isnan(Z(:))))
            fprintf('  %-38s %8s\n', cs{c,1}, 'absent'); continue
        end
        q = all(isfinite(Z), 2);
        p = loo(Z(q,:), pas(q), pus(q));
        sc = score(p, ys(q));
        if (cs{c,3})
            scb = score(loo(Xs(q,:), pas(q), pus(q)), ys(q));
            fprintf('  %-38s %8.2f %8.3f %8.2f %6d %9.3f %+7.3f\n', ...
                    cs{c,1}, sc.rmse, sc.r2, sc.r, sum(q), scb.r2, sc.r2 - scb.r2);
            S.gain = [S.gain; {cs{c,1}, scb.r2, sc.r2, sc.r2 - scb.r2, sum(q)}];
        else
            fprintf('  %-38s %8.2f %8.3f %8.2f %6d\n', cs{c,1}, sc.rmse, sc.r2, sc.r, sum(q));
        end
        S.rows = [S.rows; {cs{c,1}, sc.rmse, sc.r2, sc.r, sum(q)}];
    end

    r0 = ys - loo(Xs, pas, pus);
    fprintf('  %s\n', 'correlation with the residual of the pre-fitting model:');
    nmv = {'mean deviation from target', 'absolute deviation', 'aided SII', 'aided sensation level'};
    xs  = {mERR, aERR, sii, mSL};
    S.cor = {};
    for c = 1:4
        x = xs{c}; q = isfinite(x) & isfinite(r0);
        if (sum(q) < 8), fprintf('    %-34s %s\n', nmv{c}, 'absent'); continue; end
        [rr, pp] = corr(x(q), r0(q));
        fprintf('    %-34s r %+.2f, p %.3f, n %d\n', nmv{c}, rr, pp, sum(q));
        S.cor = [S.cor; {nmv{c}, rr, pp, sum(q)}];
    end
    % PRESPECIFICATION section 8.3: the set-aside stands only if all four
    % measures miss p < 0.10 AND no addition raises cross-validated R-squared.
    % The verdict is computed, never asserted, because the rule was fixed
    % before the ears that decide it were read.
    hit = {}; for c = 1:size(S.cor,1), if (S.cor{c,3} < 0.10), hit{end+1} = S.cor{c,1}; end, end %#ok<AGROW>
    up  = {}; for c = 1:size(S.gain,1), if (S.gain{c,4} > 0), up{end+1} = S.gain{c,1}; end, end %#ok<AGROW>
    S.hit = hit; S.up = up;
    S.setaside = isempty(hit) && isempty(up);
    if (S.setaside)
        line('prespecification 8.3', 'the set-aside STANDS: all four miss p < 0.10 and no addition raises R2');
        line('', 'the unexplained variance is listener-side rather than fitting-side');
    else
        line('prespecification 8.3', 'the set-aside FAILS and this is reported as a finding');
        if (~isempty(hit)), line('  reaching p < 0.10', strjoin(hit, '; ')); end
        if (~isempty(up)),  line('  raising matched R2', strjoin(up, '; ')); end
        line('', 'section 4.5 paragraph three, section 5 and the abstract are qualified accordingly');
    end

    % SECTION 4.5, robustness. The prescriptive formula is not uniform
    % (section 2.1), so the correlation above could in principle be a
    % difference between the two formula groups rather than an association
    % inside either. This asks directly, with the model refitted within each
    % group so that no ear is scored against a fit the other group helped
    % make. Added after the formulas were found in the analyzer records and
    % NOT prespecified: it checks a reported number and decides nothing.
    S.fml = [];
    fnv = 'verifit_inventory.csv';
    if (~isfile(fnv))
        line('formula subgroup', 'needs verifit_inventory.csv');
    else
        V = readtable(fnv, 'TextType', 'string');
        isl = V.filename_label == "lab";
        fl = V.formula(isl);
        [uf, ~, gi] = unique(V.folder(isl));
        ufm = strings(numel(uf), 1);
        for c = 1:numel(uf)
            u = unique(fl(gi == c));
            if (numel(u) == 1), ufm(c) = u; else, ufm(c) = "MIXED"; end
        end
        [got, w] = ismember(string(D.id(a(k))), uf);
        fm = repmat("none", numel(k), 1); fm(got) = ufm(w(got));
        if (any(fm == "MIXED"))
            line('WARNING', 'a folder carries two formulas on its lab rows');
        end
        qa  = isfinite(aERR) & isfinite(r0);
        nmf = ["NAL-NL1" "NAL-NL2"];
        rf  = nan(1,2); nf = zeros(1,2);
        fprintf('  %s\n', 'the prescriptive formula is not the source:');
        for c = 1:2
            m = qa & (fm == nmf(c)); nf(c) = sum(m);
            lbl = char("within the " + nmf(c) + " ears");
            if (nf(c) < 8)
                fprintf('    %-34s %d ears, too few to refit\n', lbl, nf(c)); continue
            end
            rg = ys(m) - loo(Xs(m,:), pas(m), pus(m));
            [r1, p1] = corr(aERR(m), rg); rf(c) = r1;
            fprintf('    %-34s r %+.2f, p %.3f, n %d\n', lbl, r1, p1, nf(c));
        end
        m1 = qa & (fm == nmf(1)); m2 = qa & (fm == nmf(2));
        if (sum(m1) > 2 && sum(m2) > 2)
            [~, pd] = ttest2(aERR(m1), aERR(m2));
            [~, pz] = ttest2(r0(m1), r0(m2));
            fprintf('    %-34s %.2f vs %.2f dB, p %.3f\n', ...
                    'group difference, deviation', mean(aERR(m1)), mean(aERR(m2)), pd);
            fprintf('    %-34s %+.2f vs %+.2f dB, p %.3f\n', ...
                    'group difference, residual', mean(r0(m1)), mean(r0(m2)), pz);
            S.fml = struct('r', rf, 'n', nf, 'pdev', pd, 'pres', pz);
        end

        % the same drift check the rest of section 4.5 carries
        rpool = nan;
        for c = 1:size(S.cor,1)
            if (strcmp(S.cor{c,1}, 'absolute deviation')), rpool = S.cor{c,2}; end
        end
        qt = local_quoted_fml('HAB_prediction.md');
        if (isempty(qt))
            line('manuscript text', 'no formula-subgroup sentence found in section 4.5');
        else
            got2 = [nf(1) rf(1) rpool];
            bad  = find(abs(got2 - qt) > [0 0.005 0.005]);
            nm2  = {'NAL-NL1 ears', 'within-group r', 'pooled r'};
            if (isempty(bad))
                line('manuscript text', sprintf(['section 4.5 agrees on the formula ' ...
                     'subgroup: %d ears, r %+.2f within, %+.2f pooled'], nf(1), rf(1), rpool));
            else
                for c = bad
                    line('MANUSCRIPT DIFFERS', sprintf('%s: text says %g, script says %g', ...
                         nm2{c}, qt(c), got2(c)));
                end
            end
        end
    end
    S.ok = true;
end

%% ======================================================================
%  SECTION 4.4  does the suppression index predict BENEFIT
%
%  Declared post hoc. PRESPECIFICATION section 6 closes the candidate set
%  and excludes any loudness-derived variable, so this can never be part of
%  the confirmatory analysis. The parameters are Yi Shen's, fitted in his
%  model from the quarter-octave and one-octave noise conditions, and are
%  read from outside this repository.
%  ======================================================================

function S = sec_suppression(D)
    head('SECTION 4.4', 'the suppression index against benefit, post hoc');
    S = struct('ran', false);
    fn = fullfile('..', 'Data', 'lab_fitted_39_suppression_parameters.csv');
    if (~isfile(fn))
        line('skipped', 'needs Data/lab_fitted_39_suppression_parameters.csv');
        return;
    end
    V = readtable(fn, 'TextType', 'string');
    a = D.mAid;
    w  = align(V.nea_w,      V.subject_id, D.id);
    w1 = align(V.nea_w_run1, V.subject_id, D.id);
    pp = align(V.divnorm_p,  V.subject_id, D.id);
    line('matched', sprintf('%d of the %d aided ears carry a fitted index', ...
        sum(~isnan(w(a))), sum(a)));

    % partial correlation with the predicted quantity, as in Figure 2
    X2 = [D.pta D.pta3];
    for v = {{'NEA w', w}, {'divisive-normalization p', pp}}
        nm = v{1}{1}; x = v{1}{2};
        k = a & ~isnan(x) & ~isnan(D.pptaA);
        [r, pv] = partialcorr(x(k), D.pptaA(k), X2(k,:));
        line(sprintf('partial r, %s', nm), sprintf( ...
            '%+.3f with the aided functional average, p = %.3f, n = %d (0.39 to 0.48 for the consonant measures)', ...
            r, pv, sum(k)));
    end

    % leave-one-out, on benefit, against the models of record
    fprintf('\n  %-40s %6s %8s %9s %6s\n', 'predicting benefit from', 'r', 'RMSE', 'R-sq(cv)', 'n');
    S.sel  = suprow('wPTA + PTA3 + PC (selected)',      [], D, a, w);
    S.selw = suprow('  plus NEA w',                     w, D, a, w);
    S.selp = suprow('  plus divisive-normalization p',  pp, D, a, w);
    S.sel1 = suprow('  plus NEA w from run 1 alone',    w1, D, a, w);
    S.aud  = suprow('the audiogram alone',              [], D, a, w, true);
    S.audw = suprow('  plus NEA w',                     w, D, a, w, true);

    % does it survive the consonant score, or substitute for it
    k = a & ~isnan(w) & ~isnan(D.pptaA) & ~isnan(D.pc);
    [r3, p3] = partialcorr(w(k), D.pptaA(k), [D.pta(k) D.pta3(k) D.pc(k)]);
    line('partial r, NEA w, PC held too', sprintf( ...
        '%+.3f, p = %.3f, n = %d', r3, p3, sum(k)));
    S.pr3 = r3; S.pp3 = p3;

    % is the error reduction reliable, or inside the noise
    kk = a & ~isnan(w);
    Xs = [D.pta(kk) D.pta3(kk) D.pc(kk)];
    es = loo(Xs, D.pptaA(kk), D.pptaU(kk)) - D.ahab(kk);
    ew = loo([Xs w(kk)], D.pptaA(kk), D.pptaU(kk)) - D.ahab(kk);
    d  = es.^2 - ew.^2;
    rng(7);
    B = 10000; n = numel(d); bs = zeros(B,1);
    for b = 1:B, bs(b) = mean(d(randi(n,n,1))); end
    ci = prctile(bs, [2.5 97.5]);
    line('paired squared error', sprintf( ...
        'mean reduction %+.2f dB-sq, 95%% bootstrap interval %+.2f to %+.2f, Wilcoxon p = %.3f', ...
        mean(d), ci(1), ci(2), signrank(es.^2, ew.^2)));
    S.dci = ci; S.dmean = mean(d);

    line('verdict', sprintf( ...
        'adding NEA w to the selected model moves R-sq(cv) %+.3f, to %.3f from %.3f', ...
        S.selw.r2 - S.sel.r2, S.selw.r2, S.sel.r2));
    S.ran = true;
end

function s = suprow(lbl, extra, D, a, w, audonly, bare)
    if (nargin < 6), audonly = false; end
    if (nargin < 7), bare = false; end
    k = a & ~isnan(w);                       % one common set of ears
    X = [D.pta(k) D.pta3(k)];
    if (bare), X = zeros(sum(k),0); end      % the extra column on its own
    if (~audonly), X = [X D.pc(k)]; end
    if (~isempty(extra)), X = [X extra(k)]; end
    s = score(loo(X, D.pptaA(k), D.pptaU(k)), D.ahab(k));
    fprintf('  %-40s %6.3f %8.2f %9.3f %6d\n', lbl, s.r, s.rmse, s.r2, sum(k));
end

%% ======================================================================
%  THE UNAIDED SPEECH INTELLIGIBILITY INDEX, POST HOC
%  ======================================================================

function S = sec_sii(D)
    head('SECTION 4.1', 'the unaided speech intelligibility index, post hoc');
    S = struct('ran', false);
    try
        Q = sii_unaided(D);
    catch err
        line('skipped', err.message); return;
    end
    a = D.mAid & isfinite(Q.sii);
    v = Q.sii;

    line('measurement basis', sprintf( ...
        'in-speech SNR recovered as %.1f, %.1f, %.1f, %.1f and %.1f dB against the nominal 0, 3, 4, 15 and 18', ...
        arrayfun(@(x) mean(Q.snr_meas(Q.snr == x)), [0 3 4 15 18])));
    ok = isfinite(v);
    p3 = mean(D.ac(:,[4 6 8]), 2);
    q  = quantile(p3(ok), [0 0.25 0.75 1]);
    line('behavior', sprintf( ...
        '%.3f in the mildest quartile of PTA3 falling to %.3f in the most impaired; r = %+.3f with PTA3, %+.3f with unaided PC', ...
        mean(v(ok & p3 <= q(2))), mean(v(ok & p3 >= q(3))), ...
        corr(v(ok), p3(ok)), corr(v(a), D.pc(a))));

    fprintf('\n  %-40s %6s %8s %9s %6s\n', 'predicting benefit from', 'r', 'RMSE', 'R-sq(cv)', 'n');
    S.sii = suprow('the SII alone',                   v, D, a, v, true, true);
    S.aud = suprow('the audiogram alone',             [], D, a, v, true);
    S.sel = suprow('wPTA + PTA3 + PC (selected)',     [], D, a, v);
    S.add = suprow('  plus the SII',                  v, D, a, v);

    % the levels, where the audiogram does well and the index does not
    k = a;
    S.lvlU = [loo_r2([D.pta(k) D.pta3(k)], D.pptaU(k)) loo_r2(v(k), D.pptaU(k))];
    S.lvlA = [loo_r2([D.pta(k) D.pta3(k)], D.pptaA(k)) loo_r2(v(k), D.pptaA(k))];
    line('predicting the levels', sprintf( ...
        'R-sq(cv) for the unaided average %.3f from the audiogram against %.3f from the SII; aided %.3f against %.3f', ...
        S.lvlU(1), S.lvlU(2), S.lvlA(1), S.lvlA(2)));

    % is the gain from the fourth term inside the noise
    Xs = [D.pta(k) D.pta3(k) D.pc(k)];
    es = loo(Xs, D.pptaA(k), D.pptaU(k)) - D.ahab(k);
    ev = loo([Xs v(k)], D.pptaA(k), D.pptaU(k)) - D.ahab(k);
    d  = es.^2 - ev.^2;
    rng(7);
    B = 10000; n = numel(d); bs = zeros(B,1);
    for b = 1:B, bs(b) = mean(d(randi(n,n,1))); end
    ci = prctile(bs, [2.5 97.5]);
    S.dci = ci; S.dmean = mean(d);
    line('paired squared error', sprintf( ...
        'mean reduction %+.2f dB-sq, 95%% bootstrap interval %+.2f to %+.2f, Wilcoxon p = %.3f, the SII worse in %.0f%% of resamples', ...
        mean(d), ci(1), ci(2), signrank(es.^2, ev.^2), 100*mean(bs < 0)));
    line('verdict', sprintf( ...
        'alone %.3f, below the %.3f of predicting the cohort mean; as a fourth term R-sq(cv) %+.3f, to %.3f from %.3f', ...
        S.sii.r2, -1/sum(a), S.add.r2 - S.sel.r2, S.add.r2, S.sel.r2));

    % Same rule as sec_fitting and sec_owndev: the figures section 4.1 quotes
    % are read back out of the manuscript and compared, not reprinted beside it.
    % The label was "section 4.4" until 2026-12-29 and was wrong: the unaided
    % index is discussed in 4.1, the aided one in 4.5, and 4.4 is the loudness
    % summaries and the suppression index. sii_wsens.m had it right.
    % This paragraph had no such check until 2026-12-14 and was stale, the
    % 3 kHz audiogram correction of 12-10 having moved six of its figures:
    % the SII is the one analysis that reads all ten audiometric frequencies.
    S.quoted = local_quoted_sii('HAB_prediction.md');
    got = [mean(v(ok & p3 <= q(2))) mean(v(ok & p3 >= q(3))) corr(v(a), D.pc(a)) ...
           S.sii.r2 -1/sum(a) S.lvlU(2) S.lvlU(1) S.lvlA(2) S.lvlA(1) ...
           S.sel.r2 S.add.r2 ci(1) ci(2)];
    nm = {'mildest quartile','most impaired quartile','r with unaided PC', ...
          'R-sq(cv) alone','cohort-mean baseline','unaided level from the SII', ...
          'unaided level from the audiogram','aided level from the SII', ...
          'aided level from the audiogram','selected model','plus the SII', ...
          'bootstrap lower','bootstrap upper'};
    tol = [0.0005 0.0005 0.0005 0.0005 0.0005 0.0005 0.0005 0.0005 0.0005 ...
           0.0005 0.0005 0.005 0.005];
    if (isempty(S.quoted))
        line('manuscript text', 'section 4.1 source not readable');
    else
        bad = find(abs(got - S.quoted) > tol);
        if (isempty(bad))
            line('manuscript text', sprintf(['section 4.1 agrees on all %d SII ' ...
                'figures'], numel(got)));
        else
            for b = bad
                line('MANUSCRIPT DIFFERS', sprintf('%s: text says %g, script says %g', ...
                    nm{b}, S.quoted(b), got(b)));
            end
        end
    end
    S.ran = true;
end

function v = local_quoted_sii(mdfile)
% The thirteen figures section 4.1 states for the unaided index, or [] if the
% sentences cannot be found.
    v = [];
    if (exist(mdfile, 'file') ~= 2), return; end
    t = fileread(mdfile);
    a = regexp(t, ['falling from ([\d.]+) in the mildest quartile of these ears to ' ...
        '([\d.]+) in the most impaired and correlating ([\d.]+) with unaided ' ...
        'percent correct'], 'tokens', 'once');
    b = regexp(t, ['coefficient of determination of (-?[\d.]+), which is below the ' ...
        '(-?[\d.]+) obtained by predicting the cohort mean for every ear, and it ' ...
        'predicts the two levels less well than the audiogram does, ([\d.]+) against ' ...
        '([\d.]+) for the unaided average and ([\d.]+) against ([\d.]+) for the ' ...
        'aided one'], 'tokens', 'once');
    c = regexp(t, ['moves the cross-validated coefficient of determination from ' ...
        '([\d.]+) to ([\d.]+), a reduction in squared error whose 95 percent ' ...
        'bootstrap interval runs from (-?[\d.]+) to \+([\d.]+) dB squared'], ...
        'tokens', 'once');
    if (numel(a) ~= 3 || numel(b) ~= 6 || numel(c) ~= 4), return; end
    v = cellfun(@str2double, [a b c]);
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

%% ======================================================================
%  THE LABORATORY FITTING AGAINST THE PATIENT'S OWN AID
%  ======================================================================

function S = sec_labper(D)
% A within-subject test of the same question sec_fitvar asks indirectly.
% Twenty-seven of the 40 aided participants repeated the consonant test
% wearing their own hearing aid at its own settings, so the laboratory
% NAL-NL2 fitting can be compared against the device they walked in with, in
% the same ears, with the same test, on the same day.
%
% This is POST HOC. It is not one of the tests prespecified in
% PRESPECIFICATION.md, it was not planned when the data were collected, and
% it is reported as a descriptive comparison rather than a confirmatory one.
%
% Two things are deliberately separated here. The correlation between the two
% BENEFITS is partly definitional, because both subtract the same unaided
% pPTA, which is the coupling the design of section 2.7 exists to avoid. The
% correlation between the two AIDED values shares no term and is the honest
% one. The paired difference cancels the unaided value entirely, so the
% difference and its interval are clean under either framing.
    S = struct('ok', false);
    head('LABORATORY FITTING vs OWN AID', 'within-subject, post hoc, not prespecified');

    q = D.aided & D.ownaid;
    S.n = sum(q);
    if (S.n < 5)
        line('skipped', 'too few participants with both aided conditions');
        return
    end
    pl = D.pptaA(q); pp = D.pptaP(q);          % aided pPTA, lab and own
    bl = D.ahab(q);  bp = D.phab(q);           % benefit, lab and own

    line('participants with both conditions', sprintf('%d of the %d aided', S.n, sum(D.aided)));
    line('aided pPTA, laboratory fitting', sprintf('%.2f dB (SD %.2f)', mean(pl), std(pl)));
    line('aided pPTA, own aid', sprintf('%.2f dB (SD %.2f)', mean(pp), std(pp)));
    line('benefit, laboratory fitting', sprintf('%+.2f dB (SD %.2f)', mean(bl), std(bl)));
    line('benefit, own aid', sprintf('%+.2f dB (SD %.2f)', mean(bp), std(bp)));

    % the paired difference, signed so that positive favors the laboratory
    d = pp - pl;                               % own pPTA minus lab pPTA
    S.diff = mean(d); S.sd = std(d);
    se = S.sd / sqrt(S.n); df = S.n - 1;
    S.t = S.diff / se;
    S.p = 2 * tcdf(-abs(S.t), df);
    tc = tinv(0.975, df);
    S.ci = S.diff + [-1 1] * tc * se;
    % A lower pPTA is better, so own-minus-lab IS the laboratory's advantage:
    % positive means the own aid did worse and the laboratory fitting helped.
    line('lab advantage, own minus lab pPTA', sprintf('%+.2f dB, 95%% CI [%+.2f, %+.2f]', ...
        S.diff, S.ci(1), S.ci(2)));
    line('paired t', sprintf('%+.2f on %d df, p = %.3f', S.t, df, S.p));

    [S.r_aided, S.pr_aided] = corr(pl, pp);
    S.r_benefit = corr(bl, bp);
    line('r between the two aided pPTAs', sprintf('%.3f (p = %.4f), no shared term', ...
        S.r_aided, S.pr_aided));
    line('r between the two benefits', sprintf('%.3f, INFLATED by the shared unaided value', ...
        S.r_benefit));

    % Self-selection: owning an aid is not random, so compare the 27 against
    % the aided participants who had no own-aid condition.
    o = D.aided & ~D.ownaid;
    if (any(o))
        line('', sprintf('the %d aided without an own-aid condition, for comparison:', sum(o)));
        line('  unaided pPTA, with own aid', sprintf('%.2f dB', mean(D.pptaU(q), 'omitnan')));
        line('  unaided pPTA, without', sprintf('%.2f dB', mean(D.pptaU(o), 'omitnan')));
        line('  benefit, with own aid', sprintf('%+.2f dB', mean(bl)));
        line('  benefit, without', sprintf('%+.2f dB', mean(D.ahab(o), 'omitnan')));
    end

    line('', 'the laboratory fitting gave no better consonant recognition than the');
    line('', 'device the patient arrived wearing, which tests 4.5 directly: if the');
    line('', 'fitting does not move the outcome, the residual is listener-side.');
    line('', 'Caveats: the comparison is post hoc, the own-aid condition is');
    line('', 'uncontrolled, and the two subgroups are NOT alike. Aid owners have');
    line('', 'markedly worse unaided hearing and much larger benefit, so this result');
    line('', 'speaks to experienced users with moderate loss, not to the mild cases.');
    S.ok = true;
end

%% ======================================================================
%  SEX AS A BIOLOGICAL VARIABLE
%  ======================================================================

function S = sec_sabv(D)
% NIH policy asks for sex to be examined, not merely reported. Three
% questions: does benefit differ by sex, does sex improve prediction, and
% does the model work equally well in both groups?
    head('SEX AS A BIOLOGICAL VARIABLE', 'benefit, prediction and model fairness');
    a = D.mAid;
    f = D.female(a); y = D.ahab(a);
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a);
    S.nf = sum(f); S.nm = sum(~f);

    % 1. do the predictors and the outcome differ by sex?
    fprintf('  %-26s %14s %14s %9s\n', '', sprintf('female (n=%d)',S.nf), ...
        sprintf('male (n=%d)',S.nm), 'p');
    nms = {'age','wPTA','PTA3','qVCV percent correct','measured benefit'};
    vals = {D.age(a), X(:,1), X(:,2), X(:,3), y};
    S.p = zeros(1,numel(nms));
    for k = 1:numel(nms)
        v = vals{k};
        [~, pk] = ttest2(v(f), v(~f));
        S.p(k) = pk;
        fprintf('  %-26s %14s %14s %9.3f\n', nms{k}, ms(v(f)), ms(v(~f)), pk);
    end

    % 2. does sex improve prediction?
    b0 = score(loo(X, pa, u), y);
    b1 = score(loo([X double(f)], pa, u), y);
    fprintf('  %-30s r %.3f  RMSE %.2f  R-sq(cv) %.3f\n', 'model without sex:', ...
        b0.r, b0.rmse, b0.r2);
    fprintf('  %-30s r %.3f  RMSE %.2f  R-sq(cv) %.3f\n', 'model with sex added:', ...
        b1.r, b1.rmse, b1.r2);
    T = table(X(:,1), X(:,2), X(:,3), double(f), pa, ...
        'VariableNames', {'wPTA','PTA3','PC','sex','ppta_a'});
    M = fitlm(T, 'ppta_a ~ wPTA + PTA3 + PC + sex');
    S.p_sex = M.Coefficients.pValue(strcmp(M.CoefficientNames,'sex'));
    line('sex as a coefficient', sprintf('%+.2f dB, p = %.3f', ...
        M.Coefficients.Estimate(strcmp(M.CoefficientNames,'sex')), S.p_sex));

    % 3. any interaction, and does accuracy differ between groups?
    Mi = fitlm(T, 'ppta_a ~ wPTA*sex + PTA3*sex + PC*sex');
    ii = contains(Mi.CoefficientNames, ':');
    S.p_int = min(Mi.Coefficients.pValue(ii));
    line('smallest interaction p', sprintf('%.3f (of %d sex-by-predictor terms)', ...
        S.p_int, sum(ii)));
    p = loo(X, pa, u); e = p - y;
    S.rmse_f = rms(e(f)); S.rmse_m = rms(e(~f));
    S.bias_f = mean(e(f)); S.bias_m = mean(e(~f));
    line('accuracy in women', sprintf('RMSE %.2f dB, bias %+.2f dB', S.rmse_f, S.bias_f));
    line('accuracy in men',   sprintf('RMSE %.2f dB, bias %+.2f dB', S.rmse_m, S.bias_m));
    [~, S.p_bias] = ttest2(e(f), e(~f));
    line('difference in prediction error', sprintf('p = %.3f', S.p_bias));
end

%% ======================================================================
%  CLINICAL PRECISION  what the prediction is worth for one patient
%  ======================================================================

function S = sec_clinical(D)
    head('CLINICAL PRECISION', 'what a single prediction is worth');
    a = D.mAid;
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    p = loo(X, D.pptaA(a), D.pptaU(a));
    y = D.ahab(a); e = p - y; n = numel(y);
    S.rmse = rms(e); S.mae = mean(abs(e)); S.bias = mean(e); S.pi95 = 1.96*std(e);
    line('leave-one-out error', sprintf('RMSE %.2f dB, MAE %.2f dB, bias %+.2f dB', ...
        S.rmse, S.mae, S.bias));
    line('95% interval on one prediction', sprintf('+/- %.1f dB', S.pi95));
    S.within3 = mean(abs(e) <= 3); S.within5 = mean(abs(e) <= 5); S.over10 = mean(abs(e) > 10);
    line('prediction within 3 dB', sprintf('%.0f%% of ears', 100*S.within3));
    line('prediction within 5 dB', sprintf('%.0f%% of ears', 100*S.within5));
    line('prediction out by more than 10 dB', sprintf('%.0f%% of ears', 100*S.over10));
    fprintf('  %-30s %6s %6s %6s %6s\n', 'gained more than', 'n', 'AUC', 'sens', 'spec');
    S.auc = [];
    for th = [0 3 5]
        g = y > th;
        if (sum(g) < 3 || sum(~g) < 3), continue; end
        [~,~,~,A] = perfcurve(g, p, true);
        pr = p > th;
        fprintf('  %-30s %6d %6.2f %6.2f %6.2f\n', sprintf('%d dB', th), sum(g), A, ...
            sum(pr & g)/sum(g), sum(~pr & ~g)/sum(~g));
        S.auc(end+1,:) = [th sum(g) A];
    end
    [~, o]  = sort(y); lo  = false(n,1); lo(o(1:round(n/3)))  = true;
    [~, op] = sort(p); lop = false(n,1); lop(op(1:round(n/3))) = true;
    S.lo_hit = sum(lo & lop); S.lo_n = sum(lo);
    line('lowest third by prediction', sprintf('captures %d of the %d ears that actually gained least', ...
        S.lo_hit, S.lo_n));
end

%% ======================================================================
%  FIGURES
%  ======================================================================

function T = prespec(D)
% The nine rows of section 1 of PRESPECIFICATION.md, which states them as
% already established on the 40 ears. They are quoted there to Adam Bosen as
% the basis of the two prespecified tests, so they have to be checkable from
% the code like every other number in the paper. Definitions are the frozen
% ones in section 2 of that document.
    a = D.mAid;
    pta = D.pta(a); pta3 = D.pta3(a); pc = D.pc(a);
    lvl = (pta + pta3) / 2; dif = pta - pta3;
    ac6 = D.ac(a, 9); ac8 = D.ac(a, 10);     % 6 and 8 kHz, dB HL
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);

    M = {'wPTA + PTA3 + PC (the reported model)',   [pta pta3 pc]; ...
         'level + difference + PC (rewritten)',    [lvl dif pc]; ...
         'difference + PC',                        [dif pc]; ...
         'level + PC',                             [lvl pc]; ...
         '8 kHz threshold + PC',                   [ac8 pc]; ...
         '6 kHz threshold + PC',                   [ac6 pc]; ...
         '8 kHz threshold + PTA3 + PC',            [ac8 pta3 pc]; ...
         'PC alone',                               pc; ...
         'wPTA + PTA3, no consonant test',          [pta pta3]};

    head('PRESPEC', 'section 1 of PRESPECIFICATION.md, on the 40 aided ears');
    fprintf('  %-38s %4s %9s %8s %7s\n', 'Model', 'par', 'R-sq(cv)', 'RMSE', 'r');
    T = struct('label', {{}}, 'np', [], 'r2', [], 'rmse', [], 'r', []);
    for k = 1:size(M,1)
        X = M{k,2};
        s = score(loo(X, pa, u), y);
        np = size(X,2) + 1;
        fprintf('  %-38s %4d %9.3f %8.2f %7.3f\n', M{k,1}, np, s.r2, s.rmse, s.r);
        T.label{end+1} = M{k,1};   %#ok<AGROW>
        T.np(end+1) = np; T.r2(end+1) = s.r2;        %#ok<AGROW>
        T.rmse(end+1) = s.rmse; T.r(end+1) = s.r;    %#ok<AGROW>
    end
end

function J = figdata(D)
% Write figs/figdata.json: exactly the quantities the three manuscript
% figures draw. The PLT generators in figs/ read this, so the PLT and
% MATLAB renderings cannot disagree about a number. Called by
% hab_manuscript('figdata'), which returns before make_figures and so
% leaves the tracked PNGs alone.
    a = D.mAid;
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a); n = numel(y);

    p1 = sec32_pred(D);                        % saturated interaction model
    p2 = loo(X, pa, u);                        % selected model
    s1 = score(p1, y); s2 = score(p2, y);
    J.fig1 = struct('y', y(:)', 'p1', p1(:)', 'p2', p2(:)', ...
        'mean_y', mean(y), 'lim', [-18 24], ...
        'A', struct('r', s1.r, 'rmse', s1.rmse, 'r2', s1.r2), ...
        'B', struct('r', s2.r, 'rmse', s2.rmse, 'r2', s2.r2));

    pm = zeros(n,1);
    for i = 1:n, pm(i) = mean(y([1:i-1 i+1:n])); end
    e = [rms(pm-y), rms(p1-y), rms(loo(X(:,1:2),pa,u)-y), ...
         nested_cv(D).rmse, rms(p2-y)];
    J.fig3 = struct('rmse', e, 'bound', 2.24, 'xlim', [2 8.3], ...
        'label', {{'cohort mean only', 'saturated interaction model', ...
                   'audiogram only', 'selection procedure (nested)', ...
                   'wPTA + PTA3 + PC'}});

    [Xc, nm] = candidates(D);
    A = [ones(size(Xc,1),1) Xc(:,[idx(nm,'pta') idx(nm,'pta3')])];
    fam = {{'pc','voicing','manner','place','other'}, 'qVCV'; ...
           {'drl15','drlmean','g15','g25','g35','comp'}, 'qCLS'; ...
           {'hhi','dif'}, 'RHHI-S'; ...
           {'age'}, 'age'};
    v = []; lb = {}; pv = []; fm = {};
    for g = 1:size(fam,1)
        for k = 1:numel(fam{g,1})
            j = idx(nm, fam{g,1}{k});
            [r, pp] = partialcorr(Xc(:,j), pa, A(:,2:end));
            v(end+1) = abs(r); pv(end+1) = pp;      %#ok<AGROW>
            lb{end+1} = fam{g,1}{k}; fm{end+1} = fam{g,2};   %#ok<AGROW>
        end
    end
    [v, o] = sort(v);
    % The threshold is derived, not written in: the critical |r| at p = 0.05
    % for a partial correlation with the two audiogram terms held fixed, so
    % it follows the data rather than having to be kept in step with it.
    J.fig2 = struct('r', v, 'p', pv(o), 'label', {lb(o)}, ...
        'family', {fm(o)}, 'thresh', critr(numel(pa), size(A,2)-1), ...
        'xlim', [0 0.60]);

    if (~isfolder('figs')), mkdir('figs'); end
    fid = fopen(fullfile('figs','figdata.json'), 'w');
    fprintf(fid, '%s', jsonencode(J));
    fclose(fid);
    head('FIGDATA', 'figs/figdata.json written');
end

function F = make_figures(D)
% Printed in manuscript order and under manuscript numbers. The file names
% date from an earlier ordering and do not follow it: the manuscript's
% Figure 2 is the partial correlations, written to fig3_partial.png, and its
% Figure 3 is the error bars, written to fig2_error.png.
    head('FIGURES', 'MATLAB renderings at 300 dpi; the manuscript uses the PLT figures in figs/');
    F.f1 = fig1_prediction(D);
    F.f2 = fig3_collinearity(D);
    F.f3 = fig2_error(D);
end

function fn = fig1_prediction(D)
% Predicted against measured benefit, earlier model beside the selected one.
    a = D.mAid;
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);
    p1 = sec32_pred(D);                       % earlier model
    p2 = loo(X, pa, u);                       % selected model

    f = figure('Color','w','Position',[60 60 900 430]);
    t = tiledlayout(f, 1, 2, 'TileSpacing','compact','Padding','compact');
    lim = [-18 24];
    panel(nexttile, y, p1, lim, 'A   saturated interaction model, 8 parameters', score(p1,y));
    panel(nexttile, y, p2, lim, 'B   selected model: wPTA + PTA3 + PC, 4 parameters',  score(p2,y));
    xlabel(t, 'measured benefit (dB)', 'FontSize', 11);
    ylabel(t, 'cross-validated prediction (dB)', 'FontSize', 11);
    fn = 'fig1_prediction.png';
    exportgraphics(f, fn, 'Resolution', 300);
    line('Figure 1', fn);
end

function panel(ax, y, p, lim, ttl, s)
    hold(ax, 'on');
    plot(ax, lim, lim, '-', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
    plot(ax, lim, [mean(y) mean(y)], ':', 'Color', [0.6 0.6 0.6], 'LineWidth', 1);
    scatter(ax, y, p, 42, [0.20 0.35 0.60], 'filled', 'MarkerFaceAlpha', 0.75, ...
        'MarkerEdgeColor', 'w');
    axis(ax, [lim lim]); pbaspect(ax, [1 1 1]); grid(ax, 'on'); box(ax, 'on');
    set(ax, 'FontSize', 9.5, 'GridAlpha', 0.12);
    title(ax, ttl, 'FontSize', 10, 'FontWeight', 'normal');
    text(ax, lim(1)+1.5, lim(2)-2.0, sprintf('r = %.3f', s.r), 'FontSize', 9.5);
    text(ax, lim(1)+1.5, lim(2)-5.2, sprintf('RMSE = %.2f dB', s.rmse), 'FontSize', 9.5);
    text(ax, lim(1)+1.5, lim(2)-8.4, sprintf('R^2_{cv} = %.3f', s.r2), 'FontSize', 9.5);
    text(ax, lim(2)-1.5, lim(1)+1.5, 'dotted: cohort mean', 'FontSize', 8, ...
        'Color', [0.45 0.45 0.45], 'HorizontalAlignment', 'right');
end

function p = sec32_pred(D)
% Leave-one-out predictions from the earlier model, as in section 3.2.
    a = D.mAid;
    pta = D.pta(a); drl = D.drl15(a); hhi = D.hhi(a);
    u = D.pptaU(a); y = D.ahab(a); pa = D.pptaA(a); n = numel(y);
    p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        T = table(pta(tr)-mean(pta(tr)), drl(tr)-mean(drl(tr)), hhi(tr)-mean(hhi(tr)), ...
            pa(tr), 'VariableNames', {'pta','drl','hhi','ppta_a'});
        f = fitlm(T, 'ppta_a ~ 1 + pta*drl*hhi');
        q = table(pta(i)-mean(pta(tr)), drl(i)-mean(drl(tr)), hhi(i)-mean(hhi(tr)), ...
            'VariableNames', {'pta','drl','hhi'});
        p(i) = min(max(u(i) - predict(f, q), min(y(tr))), max(y(tr)));
    end
end

function fn = fig2_error(D)
% Cross-validated error of each model against the measurement noise floor.
    a = D.mAid;
    X = [D.pta(a) D.pta3(a) D.pc(a)];
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a); n = numel(y);
    pm = zeros(n,1);
    for i = 1:n, pm(i) = mean(y([1:i-1 i+1:n])); end
    e = [rms(pm-y), rms(sec32_pred(D)-y), rms(loo(X(:,1:2),pa,u)-y), ...
         nested_cv(D).rmse, rms(loo(X,pa,u)-y)];
    lbl = {'cohort mean only','saturated interaction model','audiogram only', ...
           'selection procedure (nested)','wPTA + PTA3 + PC'};
    bound = 2.24;                             % sampling-noise lower bound

    f = figure('Color','w','Position',[60 60 760 380]);
    ax = axes(f); hold(ax,'on');
    b = barh(ax, e, 0.62, 'EdgeColor','none');
    b.FaceColor = 'flat';
    b.CData = repmat([0.62 0.68 0.78], numel(e), 1);
    b.CData(5,:) = [0.20 0.35 0.60];          % the selected model
    b.CData(1,:) = [0.82 0.82 0.82];          % the baseline
    for k = 1:numel(e)
        text(ax, e(k)+0.06, k, sprintf('%.2f', e(k)), 'FontSize', 9, ...
            'VerticalAlignment','middle');
    end
    xline(ax, bound, '--', 'Color', [0.75 0.10 0.10], 'LineWidth', 1.3);
    text(ax, bound+0.07, 5.35, 'sampling-noise lower bound', 'Color', [0.75 0.10 0.10], ...
        'FontSize', 8.5);
    set(ax, 'YTick', 1:numel(e), 'YTickLabel', lbl, 'FontSize', 9.5, ...
        'GridAlpha', 0.12, 'YDir','reverse');
    xlim(ax, [2 8.3]); grid(ax,'on'); box(ax,'on');
    xlabel(ax, 'cross-validated RMSE of predicted benefit (dB)', 'FontSize', 10.5);
    fn = 'fig2_error.png';
    exportgraphics(f, fn, 'Resolution', 300);
    line('Figure 3', fn);   % manuscript Figure 3, file fig2_error.png
end

function fn = fig3_collinearity(D)
% What each candidate retains after the audiogram is accounted for.
% Raw correlation with benefit is the wrong diagnostic here, and so is
% collinearity with the audiogram: the consonant score is the MOST
% collinear of all the candidates and is still the one that helps. The
% quantity that decides the matter is the partial correlation with the
% aided pPTA, which is what the model predicts, holding both pure-tone
% averages fixed.
    a = D.mAid;
    [X, nm] = candidates(D);
    pa = D.pptaA(a);
    ip = idx(nm,'pta'); i3 = idx(nm,'pta3');
    A = [ones(size(X,1),1) X(:,[ip i3])];

    fam = {{'pc','voicing','manner','place','other'}, 'qVCV', [0.20 0.35 0.60]; ...
           {'drl15','drlmean','g15','g25','g35','comp'}, 'qCLS', [0.85 0.45 0.10]; ...
           {'hhi','dif'}, 'RHHI-S', [0.35 0.60 0.30]; ...
           {'age'}, 'age', [0.55 0.55 0.55]};
    v = []; lb = {}; cl = []; pv = []; gp = [];
    for g = 1:size(fam,1)
        for k = 1:numel(fam{g,1})
            j = idx(nm, fam{g,1}{k});
            [r, pp] = partialcorr(X(:,j), pa, A(:,2:end));
            v(end+1) = abs(r); pv(end+1) = pp; %#ok<AGROW>
            lb{end+1} = fam{g,1}{k};           %#ok<AGROW>
            cl(end+1,:) = fam{g,3};            %#ok<AGROW>
            gp(end+1) = g;                     %#ok<AGROW>
        end
    end
    [v, o] = sort(v); lb = lb(o); cl = cl(o,:); pv = pv(o); gp = gp(o);

    f = figure('Color','w','Position',[60 60 720 500]);
    ax = axes(f); hold(ax,'on');
    xline(ax, critr(numel(pa), size(A,2)-1), '--', ...
        'Color', [0.65 0.65 0.65], 'LineWidth', 1);
    for k = 1:numel(v)
        plot(ax, [0 v(k)], [k k], '-', 'Color', [cl(k,:) 0.45], 'LineWidth', 1.6);
        if (pv(k) < 0.05)
            scatter(ax, v(k), k, 74, cl(k,:), 'filled', 'MarkerEdgeColor','w');
        else
            scatter(ax, v(k), k, 62, cl(k,:), 'LineWidth', 1.4);
        end
        text(ax, v(k)+0.016, k, sprintf('%.2f', v(k)), 'FontSize', 8.5, ...
            'VerticalAlignment','middle', 'Color', [0.35 0.35 0.35]);
    end
    set(ax, 'YTick', 1:numel(v), 'YTickLabel', lb, 'FontSize', 9.5, 'GridAlpha', 0.12);
    xlim(ax, [0 0.60]); ylim(ax, [0.4 numel(v)+0.6]); grid(ax,'on'); box(ax,'on');
    xlabel(ax, ['partial |r| with the aided pPTA, holding wPTA and PTA3 fixed'], ...
        'FontSize', 10.5);
    text(ax, 0.318, 1.6, 'p = 0.05', 'FontSize', 8.5, 'Color', [0.5 0.5 0.5]);
    h = gobjects(1, size(fam,1));
    for g = 1:size(fam,1)
        h(g) = scatter(ax, nan, nan, 74, fam{g,3}, 'filled');
    end
    legend(ax, h, fam(:,2)', 'Location','southeast', 'FontSize', 9, 'Box','off');
    text(ax, 0.015, numel(v)-0.1, 'filled: p < 0.05', 'FontSize', 8.5, ...
        'Color', [0.45 0.45 0.45]);
    fn = 'fig3_partial.png';
    exportgraphics(f, fn, 'Resolution', 300);
    line('Figure 2', fn);   % manuscript Figure 2, file fig3_partial.png
end

function s = sec32_quiet(D)
% the earlier model's cross-validated score, computed as in section 3.2
    a = D.mAid;
    pta = D.pta(a); drl = D.drl15(a); hhi = D.hhi(a);
    u = D.pptaU(a); y = D.ahab(a); pa = D.pptaA(a); n = numel(y);
    p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        Tt = table(pta(tr)-mean(pta(tr)), drl(tr)-mean(drl(tr)), hhi(tr)-mean(hhi(tr)), ...
            pa(tr), 'VariableNames', {'pta','drl','hhi','ppta_a'});
        f = fitlm(Tt, 'ppta_a ~ 1 + pta*drl*hhi');
        q = table(pta(i)-mean(pta(tr)), drl(i)-mean(drl(tr)), hhi(i)-mean(hhi(tr)), ...
            'VariableNames', {'pta','drl','hhi'});
        p(i) = min(max(u(i) - predict(f, q), min(y(tr))), max(y(tr)));
    end
    s = score(p, y);
end

%% ======================================================================
%  UNAIDED BLOCKS  how much of the prediction survives one block
%  ======================================================================
%
% Every model in this paper uses the unaided percent correct from the pooled
% four-block confusion matrix, 200 trials. The clinical claim is about one
% block, so the question is whether a single block carries the prediction.
% Reported as a range across the four and as their mean, never as the best of
% them, which would be selection on the outcome.

function S = sec_blocks(D)
    a = D.mAid;
    X2 = [D.pta(a) D.pta3(a)]; B = D.pcb(a,:);
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);

    head('UNAIDED BLOCKS', 'does one block carry the prediction');
    m4 = mean(B, 2, 'omitnan');
    line('mean of the four block scores', sprintf( ...
        'r %.4f with the pooled-matrix PC, mean difference %+.2f points', ...
        corr(m4, D.pc(a), 'rows', 'complete'), mean(m4 - D.pc(a), 'omitnan')));
    line('within-ear SD across blocks', sprintf('%.2f points, median', ...
        median(std(B, 0, 2, 'omitnan'), 'omitnan')));

    fprintf('\n  %-36s %6s %8s %9s %6s\n', 'unaided PC from', 'r', 'RMSE', 'R-sq(cv)', 'n');
    S.pooled = blkrow('the pooled matrix (of record)', [X2 D.pc(a)], pa, u, y);
    S.block = nan(1,4);
    for b = 1:4
        s = blkrow(sprintf('block %d alone', b), [X2 B(:,b)], pa, u, y);
        S.block(b) = s.r2;
    end
    S.mean4 = blkrow('the mean of all four blocks', [X2 m4], pa, u, y);
    S.aud   = blkrow('nothing, audiogram only', X2, pa, u, y);

    line('single block', sprintf( ...
        'R-sq(cv) %.3f to %.3f across the four, mean %.3f, against %.3f pooled and %.3f for the audiogram alone', ...
        min(S.block), max(S.block), mean(S.block), S.pooled.r2, S.aud.r2));
end

function s = blkrow(lbl, X, pa, u, y)
    k = all(~isnan([X pa u y]), 2);
    s = score(loo(X(k,:), pa(k), u(k)), y(k));
    fprintf('  %-36s %6.3f %8.2f %9.3f %6d\n', lbl, s.r, s.rmse, s.r2, sum(k));
end

%% ======================================================================
%  TABLE 4  forcing each remaining candidate into the model
%  ======================================================================

function T = table4(D)
    head('TABLE 4', 'Effect of forcing each remaining candidate into the model');
    a = D.mAid;
    [X, nm] = candidates(D);
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);
    base = [idx(nm,'pta') idx(nm,'pta3') idx(nm,'pc')];
    fprintf('  %-38s %6s %8s %9s\n', 'Model', 'r', 'RMSE', 'R-sq(cv)');
    prt2('wPTA + PTA3 + PC (selected)', score(loo(X(:,base), pa, u), y));
    add = {'drl15','dynamic-range loss at 1.5 kHz'; ...
           'drlmean','mean dynamic-range loss'; ...
           'g15','gain required at soft input'; ...
           'g25','gain required at medium input'; ...
           'g35','gain required at loud input'; ...
           'comp','soft-minus-loud gain difference'; ...
           'hhi','RHHI-S total'; ...
           'dif','weekly difficulty scale'; ...
           'age','age'};
    T.rows = cell(size(add,1), 2);
    for k = 1:size(add,1)
        j = [base idx(nm, add{k,1})];
        s = score(loo(X(:,j), pa, u), y);
        prt2(['plus ' add{k,2}], s);
        T.rows(k,:) = {add{k,1}, s};
    end
end

%% ======================================================================
%  SECTION 3.5  why loudness and self-report drop out
%  ======================================================================

function S = sec35(D)
    % Manuscript section 3.3. The function name reflects an earlier numbering.
    head('SECTION 3.3', 'Collinearity, subset searches and selection stability');
    a = D.mAid;
    [X, nm] = candidates(D);
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);
    ip = idx(nm,'pta'); i3 = idx(nm,'pta3');

    qcls = cellfun(@(s) idx(nm,s), {'drl15','drlmean','g15','g25','g35','comp'});
    hhis = cellfun(@(s) idx(nm,s), {'hhi','dif'});
    vcv  = cellfun(@(s) idx(nm,s), {'pc','voicing','manner','place','other'});
    aud  = [ip i3];

    gains = cellfun(@(s) idx(nm,s), {'g15','g25','g35'});
    rg = arrayfun(@(k) max(abs([corr(X(:,k),X(:,ip)) corr(X(:,k),X(:,i3))])), gains);
    rgm = arrayfun(@(k) min(abs([corr(X(:,k),X(:,ip)) corr(X(:,k),X(:,i3))])), gains);
    line('loudness gain vs the two PTAs', sprintf('r = %.2f to %.2f', min(rgm), max(rg)));
    for k = hhis
        line(sprintf('%s vs the two PTAs', nm{k}), sprintf('r = %.2f and %.2f', ...
            corr(X(:,k),X(:,ip)), corr(X(:,k),X(:,i3))));
    end
    k5 = idx(nm,'drl15');
    line('dynamic-range loss at 1.5 kHz', sprintf('r = %.3f with benefit, %.2f with PTA3', ...
        corr(X(:,k5), y), corr(X(:,k5), X(:,i3))));

    S.aud_qcls = best_subset(X, pa, u, y, [aud qcls], 3, nm);
    line('best subset from audiogram + qCLS', S.aud_qcls.txt);
    S.aud_hhi  = best_subset(X, pa, u, y, [aud hhis], 3, nm);
    line('best subset from audiogram + RHHI-S', S.aud_hhi.txt);
    S.aud_vcv  = best_subset(X, pa, u, y, [aud vcv], 3, nm);
    line('best subset from audiogram + qVCV', S.aud_vcv.txt);
    S.no_aud   = best_subset(X, pa, u, y, [qcls hhis], 3, nm);
    line('best subset from qCLS + RHHI-S only', S.no_aud.txt);

    % how often each predictor is chosen when the search is repeated per fold
    n = numel(y); cnt = zeros(1, numel(nm));
    for i = 1:n
        m = true(n,1); m(i) = false;
        j = pick(X(m,:), pa(m), u(m), y(m), 1:numel(nm), 3);
        cnt(j) = cnt(j) + 1;
    end
    [~, o] = sort(cnt, 'descend');
    S.stability = cnt;
    line('selection stability over the folds', strjoin(arrayfun(@(k) ...
        sprintf('%s %d/%d', nm{k}, cnt(k), n), o(1:4), 'uni', 0), ', '));
end

function B = best_subset(X, pa, u, y, pool, kmax, nm)
    j = pick(X, pa, u, y, pool, kmax);
    B.j = j; B.score = score(loo(X(:,j), pa, u), y);
    B.txt = sprintf('%s  (r %.3f, RMSE %.2f, R-sq(cv) %.3f)', ...
        strjoin(nm(j), ' + '), B.score.r, B.score.rmse, B.score.r2);
end

function jb = pick(X, pa, u, y, pool, kmax)
    eb = Inf; jb = [];
    for k = 1:kmax
        C = nchoosek(pool, k);
        for i = 1:size(C,1)
            e = rms(loo(X(:,C(i,:)), pa, u) - y);
            if (e < eb), eb = e; jb = C(i,:); end
        end
    end
end

function s = nested_cv(D)
% Repeat the whole subset search inside every training fold.
    a = D.mAid;
    [X, ~] = candidates(D);
    pa = D.pptaA(a); u = D.pptaU(a); y = D.ahab(a);
    n = numel(y); p = zeros(n,1);
    for i = 1:n
        m = true(n,1); m(i) = false;
        j = pick(X(m,:), pa(m), u(m), y(m), 1:size(X,2), 3);
        b = [ones(n-1,1) X(m,j)] \ pa(m);
        p(i) = u(i) - [1 X(i,j)] * b;
    end
    s = score(p, y);
end

%% ======================================================================
%  shared machinery
%  ======================================================================

function p = loo(X, target, u)
% Leave-one-out prediction of BENEFIT: fit the aided pPTA, then subtract
% from the measured unaided pPTA. Keeping the unaided value out of the
% predictors is what makes its measurement error cancel in the residual.
    n = numel(target); p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1 i+1:n];
        b = [ones(n-1,1) X(tr,:)] \ target(tr);
        p(i) = u(i) - [1 X(i,:)] * b;
    end
end

function s = score(p, y)
    s.r = corr(p, y);
    s.rmse = rms(p - y);
    s.mae = mean(abs(p - y));
    s.r2 = 1 - sum((p - y).^2) / sum((y - mean(y)).^2);
end

function prt(lbl, s, ismean)
    if (ismean)
        fprintf('  %-36s %6s %8.2f %8.2f %9.3f\n', lbl, 'n/a', s.rmse, s.mae, s.r2);
    else
        fprintf('  %-36s %6.3f %8.2f %8.2f %9.3f\n', lbl, s.r, s.rmse, s.mae, s.r2);
    end
end
function prt2(lbl, s)
    fprintf('  %-38s %6.3f %8.2f %9.3f\n', lbl, s.r, s.rmse, s.r2);
end

function v = vif(X)
    n = size(X,1); v = zeros(1, size(X,2));
    for k = 1:size(X,2)
        o = setdiff(1:size(X,2), k);
        Z = [ones(n,1) X(:,o)];
        yh = Z * (Z \ X(:,k));
        r2 = 1 - sum((yh - X(:,k)).^2) / sum((X(:,k) - mean(X(:,k))).^2);
        v(k) = 1 / (1 - r2);
    end
end

function [X, nm] = candidates(D)
% The 16 candidate predictors, for the aided cohort, in a fixed order.
    a = D.mAid; kf = [2 4 6 8];                  % 0.5, 1, 2, 4 kHz
    g = D.cls - reshape(D.clsnh, [1 10 10]);     % gain to normal loudness
    drl = (D.clsnh(:,10) - D.clsnh(:,1))' - squeeze(D.cls(:,:,10) - D.cls(:,:,1));
    F = zeros(sum(a), 5); s = find(a);
    for i = 1:numel(s), F(i,:) = vcvfeat(squeeze(D.ccm(s(i),:,:)), D.cns); end
    X = [D.pta(a), D.pta3(a), drl(a,5), mean(drl(a,kf), 2), ...
         mean(squeeze(g(a,kf,3)), 2), mean(squeeze(g(a,kf,5)), 2), ...
         mean(squeeze(g(a,kf,7)), 2), ...
         mean(squeeze(g(a,kf,3)) - squeeze(g(a,kf,7)), 2), ...
         F, D.hhi(a), D.dif(a), D.age(a)];
    nm = {'pta','pta3','drl15','drlmean','g15','g25','g35','comp', ...
          'pc','voicing','manner','place','other','hhi','dif','age'};
    X(isnan(X)) = 0;
end

function r = critr(n, k)
% Critical |r| at p = 0.05, two-tailed, for a partial correlation on n
% observations with k variables held fixed: df = n - 2 - k.
    df = n - 2 - k;
    t = tinv(0.975, df);
    r = t / sqrt(t^2 + df);
end

function k = idx(nm, s)
    k = find(strcmp(nm, s), 1);
end

function f = vcvfeat(m, cns)
% Percent of trials on which the consonant, and each of voicing, manner and
% place, was received correctly. An "other" response is wrong for all.
    vc = ismember(cns, ["b" "d" "g" "n" "v" "z"]);
    mn = zeros(1,10);
    mn(ismember(cns, ["b" "d" "g" "k" "t"])) = 1;
    mn(ismember(cns, ["s" "sh" "v" "z"]))    = 2;
    mn(ismember(cns, "n"))                   = 3;
    pl = zeros(1,10);
    pl(ismember(cns, ["b" "v"]))             = 1;
    pl(ismember(cns, ["d" "t" "s" "z" "n"])) = 2;
    pl(ismember(cns, "sh"))                  = 3;
    pl(ismember(cns, ["g" "k"]))             = 4;
    t = sum(m(:));
    f = [100*sum(diag(m(:,1:10)))/t, 100*agree(m,vc)/t, 100*agree(m,mn)/t, ...
         100*agree(m,pl)/t, 100*sum(m(:,11))/t];
end

function a = agree(m, f)
    a = 0;
    for i = 1:10
        for j = 1:10
            if (f(i) == f(j)), a = a + m(i,j); end
        end
    end
end

function s = ms(x)
    s = sprintf('%.1f (%.1f)', mean(x,'omitnan'), std(x,'omitnan'));
end
function head(a, b)
    fprintf('\n%s\n  %s  %s\n%s\n', repmat('=',1,74), a, b, repmat('=',1,74));
end
function line(a, b)
    fprintf('  %-38s %s\n', [a ':'], b);
end
function show_score(lbl, s)
    fprintf('  %-38s r %.3f, RMSE %.2f dB, MAE %.2f dB, R-sq(cv) %.3f\n', ...
        [lbl ':'], s.r, s.rmse, s.mae, s.r2);
end

%% ======================================================================
%  data assembly
%  ======================================================================

function S = sec_qcls_icc(D)
% Within-session repeatability of the six qCLS summaries, for section 4.4.
%
% Each listener scaled loudness twice per stimulus condition in one session.
% The manuscript's predictors are the MEAN of the two runs of condition 1,
% the tone, so ICC(A,2) is the figure that applies to them; ICC(A,1) would
% describe a single run and is lower. The six summaries are defined here
% exactly as in candidates(), on each run separately.
%
% WHAT THIS IS NOT. Both runs come from one session, so these are a CEILING
% on across-session repeatability, which is the quantity a repeatability
% criterion normally names. The hearing-loss listeners are the rows to read:
% an ICC depends on the spread of the sample and the normal hearers widen it.
% qcls_icc.m reports all three conditions, three groups and three ICC forms
% with bootstrap intervals; this prints only what section 4.4 states.

    A = []; B = []; isHL = [];
    for i = 1:size(D.clsraw,1)
        k = find(D.clscnd(i,:) == 1);
        if (numel(k) ~= 2), continue; end
        c1 = squeeze(D.clsraw(i,k(1),:,:));  c2 = squeeze(D.clsraw(i,k(2),:,:));
        if (any(~isfinite(c1(:))) || any(~isfinite(c2(:)))), continue; end
        A(end+1,:) = qsumm(c1, D.clsnh);     %#ok<AGROW>
        B(end+1,:) = qsumm(c2, D.clsnh);     %#ok<AGROW>
        isHL(end+1,1) = (i > D.clsnnh);      %#ok<AGROW>
    end
    isHL = logical(isHL);

    nm = {'dynamic-range loss at 1.5 kHz', 'dynamic-range loss, 4-frequency mean', ...
          'gain to normal loudness, CU 15 (soft)', 'gain to normal loudness, CU 25', ...
          'gain to normal loudness, CU 35 (loud)', 'compression, CU 15 minus CU 35'};
    head('qCLS REPEATABILITY', 'within session, a CEILING on across-session; hearing-loss listeners');
    fprintf('  %-40s %3s %9s %9s\n', 'summary', 'n', 'ICC(A,2)', 'ICC(A,1)');
    S = struct('name', {nm}, 'a2', [], 'a1', []);
    for j = 1:6
        Y = [A(isHL,j) B(isHL,j)];
        [a1, a2] = icc2(Y);
        S.a1(j) = a1;  S.a2(j) = a2;
        fprintf('  %-40s %3d %9.3f %9.3f\n', nm{j}, size(Y,1), a2, a1);
    end
    [lo, jlo] = min(S.a2);  [hi, jhi] = max(S.a2);
    line('two-run means, the form used as predictors', sprintf( ...
        '%.2f (%s) to %.2f (%s)', lo, shortnm(jlo), hi, shortnm(jhi)));
    line('', 'so the section 3.3 null is not attributable to unreliable predictors');
end

function t = shortnm(j)
    sn = {'drl 1.5 kHz','drl mean','soft gain','medium gain','loud gain','compression'};
    t = sn{j};
end

function v = qsumm(c, clsnh)
% The six summaries, as candidates() defines them, on one run.
    kf = [2 4 6 8];  cu = [3 5 7];
    g = c - clsnh;
    drl = (clsnh(:,10) - clsnh(:,1)) - (c(:,10) - c(:,1));
    v = [drl(5), mean(drl(kf)), ...
         mean(g(kf,cu(1))), mean(g(kf,cu(2))), mean(g(kf,cu(3))), ...
         mean(g(kf,cu(1)) - g(kf,cu(3)))];
end

function [a1, a2] = icc2(Y)
% Absolute-agreement ICC, two-way, for a single run (a1) and for the mean of
% two runs (a2). McGraw and Wong; equivalently Shrout and Fleiss (2,1)/(2,k).
    [n, k] = size(Y);
    gm = mean(Y(:));  rm = mean(Y, 2);  cm = mean(Y, 1);
    msr = k * sum((rm - gm).^2) / (n - 1);
    msc = n * sum((cm - gm).^2) / (k - 1);
    mse = sum(sum((Y - rm - cm + gm).^2)) / ((n - 1) * (k - 1));
    a1 = (msr - mse) / (msr + (k-1)*mse + k*(msc - mse)/n);
    a2 = (msr - mse) / (msr + (msc - mse)/n);
end

function D = load_all
    xls = fullfile('.', 'QuickTests_DATA.xlsx');

    % ---- audiogram -----------------------------------------------------
    A = readtable(xls, 'Sheet', 'Audio and Tymps');
    D.id = string(A{:,1});
    n = numel(D.id);
    D.age = A{:,2};
    D.female = startsWith(upper(string(A{:,3})), 'F');
    D.ac = table2array(A(:,5:14));            % 0.25 to 8 kHz
    D.frq = [250 500 750 1000 1500 2000 3000 4000 6000 8000];  % the columns of D.ac
    D.pta3 = mean(D.ac(:,[4 6 8]), 2);        % 1, 2 and 4 kHz
    D.pta3_col = table2array(A(:,15));        % the workbook's own column
    D.ptaw = [0.0957287186 0.3791137341 0.3180954286 0.2070621186];
    D.pta = D.ac(:, [1 5 8 10]) * D.ptaw';    % 0.25, 1.5, 4 and 8 kHz

    % ---- RHHI-S and the weekly difficulty scale ------------------------
    H = readtable(xls, 'Sheet', 'Hearing Hx');
    D.hhi = align(H{:,18}, string(H{:,1}), D.id);
    D.dif = align(H{:,23}, string(H{:,1}), D.id);

    % ---- per-block qVCV scores from the workbook -----------------------
    V = readtable(xls, 'Sheet', 'qVCV');
    vid = string(V{:,1});
    cl = @(x) setnan(x, 60, 0);
    D.runU = align(cl(table2array(V(:,8:11))), vid, D.id);   % 4 scored unaided
    D.prU  = align(cl(table2array(V(:,7))),    vid, D.id);   % unaided practice
    D.aidS = align(cl(table2array(V(:,15))),   vid, D.id);   % scored aided
    D.aidP = align(cl(table2array(V(:,14))),   vid, D.id);   % aided practice
    D.runUmean = mean(D.runU, 2, 'omitnan');
    % Columns 3:6 are per-block percent correct (8:11 are the matching pPTA
    % values; using 8:11 as PC yields plausible-looking nonsense). Three
    % Run-3 entries in the workbook are above 100 (two at 746 and one at
    % 338) and are screened to NaN here, so the block-3 row of
    % sec_blocks rests on 37 of the 40 aided ears.
    pcu = align(setnan(table2array(V(:,3:6)), 100, 0), vid, D.id);
    pca = align(setnan(table2array(V(:,13)),  100, 0), vid, D.id);

    % ---- confusion matrices --------------------------------------------
    Q = load('qvcv_ccm.mat', 'ccms', 'uids', 'ucns');
    D.cns = string(Q.ucns(:))';
    D.ccm = nan(n, 10, 11);
    [tf, loc] = ismember(string(Q.uids), D.id);
    D.ccm(loc(tf), :, :) = double(Q.ccms(tf, :, :));
    D.pc = nan(n,1);
    for k = 1:n
        m = squeeze(D.ccm(k,:,:));
        if (~any(isnan(m(:)))), D.pc(k) = 100 * sum(diag(m(:,1:10))) / sum(m(:)); end
    end

    % ---- archived pPTA, unaided and aided -------------------------------
    % The record ID encodes the condition in its second character: L unaided,
    % A fitted in the laboratory, P the participant's own aid. il/iul are the
    % laboratory-aided pairs and ip/iup the own-aid pairs. Every aided value
    % used for prediction comes from il, so the aided condition is uniform;
    % the own-aid records are a separate condition, read in here for
    % sec_labper and used nowhere else.
    B = load('benefit.mat', 'ID', 'ppta', 'il', 'iul', 'ip', 'iup');
    bid = string(B.ID);
    D.ppta = nan(n,1);
    [tf, loc] = ismember(bid(1:98), D.id);
    D.ppta(loc(tf)) = B.ppta(tf);
    D.pptaU = nan(n,1); D.pptaA = nan(n,1);
    [tf, loc] = ismember(bid(B.iul), D.id);      % iul and il pair positionally
    D.pptaU(loc(tf)) = B.ppta(B.iul(tf));
    D.pptaA(loc(tf)) = B.ppta(B.il(tf));
    D.aided = ~isnan(D.pptaA);
    D.ahab = D.pptaU - D.pptaA;

    D.pptaP = nan(n,1);
    [tf, loc] = ismember(bid(B.iup), D.id);      % iup and ip pair positionally
    D.pptaP(loc(tf)) = B.ppta(B.ip(tf));
    D.ownaid = ~isnan(D.pptaP);
    D.phab = D.pptaU - D.pptaP;

    % ---- loudness contours ------------------------------------------------
    C = load('qcls_data.mat', 'id', 'elcb', 'tcnd', 'nnh');
    ell = nan(size(C.elcb,1), 10, 10);
    for i = 1:size(C.elcb,1)
        kk = (C.tcnd(i,:) == 1);                 % narrowest band condition
        if (any(kk)), ell(i,:,:) = mean(C.elcb(i,kk,:,:), 2, 'omitnan'); end
    end
    D.cls = nan(n, 10, 10);
    [tf, loc] = ismember(string({C.id.name})', D.id);
    D.cls(loc(tf), :, :) = ell(tf, :, :);
    D.clsnh = squeeze(mean(ell(1:C.nnh,:,:), 1, 'omitnan'));
    D.hasCLS = ~isnan(D.cls(:,1,1));
    D.clsraw = C.elcb;  D.clscnd = C.tcnd;  D.clsnnh = C.nnh;   % per-run, for sec_qcls_icc
    % No max(3,.) floor here. This quantity is nhDR - ownDR, so a small own
    % range makes it LARGE and a 3 dB floor acts on the opposite tail: of the
    % 40 aided ears it caught 4, whose own ranges were 97.2 to 100.3 dB, the
    % widest in the cohort, and forced them to look like a 3 dB reduction.
    % Diagnosed and removed in hab_prediction.m; kept consistent here. Guard a
    % degenerate fit as ownDR, not as the reduction.
    D.drl15 = (D.clsnh(5,10) - D.clsnh(5,1)) - (D.cls(:,5,10) - D.cls(:,5,1));

    % ---- analysis masks ----------------------------------------------------
    D.mFull = ~isnan(D.pta) & ~isnan(D.ppta) & ~isnan(D.hhi);
    D.mAid  = D.aided & ~isnan(D.pta3) & ~isnan(D.pc) & ~isnan(D.hhi) & D.hasCLS;

    % ---- reliability constants used in several sections --------------------
    d = [D.runU(:,1) - D.runU(:,3); D.runU(:,2) - D.runU(:,4)];
    D.sd1 = std(d(~isnan(d))) / sqrt(2);
    k = ~isnan(D.prU) & sum(~isnan(D.runU), 2) == 4;
    D.sdP = sqrt(max(D.sd1^2, var(D.prU(k) - mean(D.runU(k,:), 2)) - D.sd1^2/4));

    % ---- figures quoted in section 3.7 -------------------------------------
    D.off_all = mean(D.ppta(D.mFull | ~isnan(D.ppta)) - ...
                     D.runUmean(D.mFull | ~isnan(D.ppta)), 'omitnan');
    a = D.mAid;
    q = ~isnan(pcu(a,1)) & ~isnan(pca(a));
    pu = mean(pcu(a,:), 2, 'omitnan'); pa = pca(a);
    q = q & ~isnan(pu);
    D.pcu = mean(pu(q)); D.pca = mean(pa(q)); D.pcn = sum(q);
    D.pcb = pcu;    % per-block unaided percent correct, the four scored runs
    D.pcn_up = sum(pa(q) > pu(q));
    [~, D.pcp] = ttest(pa(q), pu(q));
end

function y = align(x, srcid, dstid)
    [tf, loc] = ismember(dstid, srcid);
    y = nan(numel(dstid), size(x,2));
    y(tf,:) = x(loc(tf), :);
end

function x = setnan(x, hi, lo)
    x(x > hi | x < lo) = NaN;                 % data-entry outliers
end
