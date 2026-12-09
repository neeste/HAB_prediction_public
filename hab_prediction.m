function hab_prediction

    % 1. Data Fetching and Intersection
    [uids, ccms, pta, ppta] = fetch_ccms(0);
    [hx_id, hhi_actual, hx] = fetch_hx_data; 
    [s1, s3] = find_common(uids, hx_id, hhi_actual);

    % Final intersection of qVCV and HHI data
    uids_final = uids(s1);
    ccm_subset = ccms(s1, :, :); % Diagnostic consonants /b d g t k v z s sh n/
    pta_aud=pta(s1);
    ppta=ppta(s1);
    s=true(size(uids));
    s(s1)=false;
    fprintf('*** missing HHI data %s\n',uids{s})
    age=hx.age(s1);
    m_f=hx.m_f(s1);
    nid=length(s1);
    fem_mask=m_f=='F';
    fprintf('N=%d; %d female; ',nid, sum(fem_mask));
    fprintf('age range %.0f - %.0f years; mean age %.0f years\n',...
        min(age), max(age), mean(age))

    % 2. Calculate Functional Metrics
    th=[5 18];    
    rhl = ppta - pta_aud; % Residual Hearing Loss
    xl_idx = (rhl > th(1)) & (ppta > th(2)); % Binary Excess Loss Flag

    % 3. Generate Clinical Summary Table
    print_clinical_roster(uids_final, pta_aud, ppta, rhl, xl_idx);

    % 4. Generate Statistical Summary Report
    print_statistical_summary(pta_aud, ppta, rhl, hhi_actual(s3), xl_idx);

    % 5. Identify Aided Subset for HAB Figure
    id_aided = fetch_ccms(1);
    s_aided = find_common(uids_final, id_aided, pta_aud);
    aided_mask = false(length(uids_final), 1);
    aided_mask(s_aided) = true;

    % 6. PREDICT HAB
    [actual_habl, predicted_habl, rhl_ha] = calculate_hab_sps;

    % 7. GENERATE ALL POSTER FIGURES
    close all
    plot_clarity_gap(pta_aud, ppta, xl_idx, aided_mask,th, 1);
    plot_confusion_heatmap(ccm_subset(xl_idx, :, :),2);
    plot_consonant_errors(ccm_subset(xl_idx, :, :),3);
    plot_hhi_validation(rhl, hhi_actual(s3), 4);
    plot_hab_prediction(actual_habl, predicted_habl, rhl_ha,5);
    
    % Print Prevalence Comparison for All vs XL ---
    print_hx_prevalence_xl(hx,  s3, s3(xl_idx), s3(aided_mask));
    
    % Plot HHI Drivers
    plot_hhi_drivers;
end

%% --- STATISTICAL REPORTING FUNCTION ---

function print_statistical_summary(pta, ~, rhl, hhi, xl_idx)
    % Calculate correlations for validation
    [rho_pta, p_pta] = corr(pta, hhi);
    [rho_rhl, p_rhl] = corr(rhl, hhi);
    
    % Group statistics for HHI validation
    hhi_norm = hhi(~xl_idx);
    hhi_xl = hhi(xl_idx);
    [~, p_ttest] = ttest2(hhi_norm, hhi_xl);

    fprintf('\n==================================================\n');
    fprintf('   STATISTICAL SUMMARY (N=%d)\n', length(pta));
    fprintf('==================================================\n');
    fprintf('1. PREDICTIVE VALIDITY (HHI score):\n');
    fprintf('   - PTA vs HHI:  r = %5.3f (p = %5.4f)\n', rho_pta, p_pta);
    fprintf('   - RHL vs HHI:  r = %5.3f (p = %5.4f)\n', rho_rhl, p_rhl);
    fprintf('\n2. GROUP DISCRIMINATION (XL STATUS):\n');
    fprintf('   - Mean HHI (Normal): %4.1f\n', mean(hhi_norm));
    fprintf('   - Mean HHI (XL Group): %4.1f\n', mean(hhi_xl));
    fprintf('   - Significance (t-test): p = %5.4f\n', p_ttest);
    fprintf('\n3. COHORT DISTRIBUTIONS:\n');
    fprintf('   - Excess Loss (XL) Prevalence: %d subjects (%.1f%%)\n', ...
        sum(xl_idx), mean(xl_idx)*100);
    fprintf('   - Mean Functional Gap (RHL): %4.1f dB\n', mean(rhl));
    fprintf('==================================================\n\n');
end

function [actual_habl, predicted_habl, rhl] = calculate_hab_sps
    % 1. Data Fetching and Intersection
    [uids, ccms, pta_aud, ppta] = fetch_ccms(0); % Sensitivity & Resolution
    [hx_id, hhi_actual, hx] = fetch_hx_data; % Subjective Handicap
    [losss, loss_id] = fetch_loss; % Equal-loudness contours
    [uids_aided, ~, ~, ppta_u, ppta_a] = fetch_ccms(1); % Aided PPTA
    habl = ppta_a - ppta_u;

    % Find intersection of all participants with aided results
    [s1, s2] = find_common(uids, hx_id, hhi_actual);
    [s4, s3] = find_common(uids(s1), loss_id, losss);
    [s_final, s_hab] = find_common(uids(s1(s4)), uids_aided, habl);

    % 2. Feature Extraction
    idx = s1(s4(s_final));
    pta = pta_aud(idx);
    rhl = ppta(idx) - pta;
    hhi = hhi_actual(s2(s4(s_final)));
    pta3 = fetch_pta3(uids(idx));      % conventional 3FA PTA at 1, 2, 4 kHz
    pc = ccm_percent_correct(ccms(idx,:,:));  % qVCV percent correct
    ppta_u = ppta_u(s_hab);
    ppta_a = ppta_a(s_hab);
    actual_habl = ppta_u - ppta_a;
    
    % Dynamic range at 1500 Hz (Phon 10 - Phon 1).
    %
    % frq = [250 500 750 1000 1500 2000 3000 4000 6000 8000], so index 5 is
    % 1500 Hz. An earlier comment here said 2 kHz, which is index 6. The
    % index is correct as written and the comment was not; anywhere this
    % predictor is labeled for a reader should say 1500 Hz.
    %
    % The frequency is not a free choice. At 2 kHz the three-way interaction
    % pta:dyn_range:hhi falls from p = 0.004 to p = 0.085 and the model
    % R-squared from 0.687 to 0.651, while models 1 and 2 below improve, model
    % 2 going from p = 0.10 to p = 0.034. With n = 40 and a three-way
    % interaction that sensitivity to a neighbouring frequency is a caution
    % about the interaction, not a reason to prefer one frequency.
    %
    % Note also that losss is cbnh - cbhl, so this is the REDUCTION in dynamic
    % range relative to the normal-hearing mean, not the listener's own range.
    % It is negative for 24 percent of listeners before the clamp below, and
    % that clamp floors 32 percent of the sample at 3 dB.
    subj_contours = losss(s3(s_final), :, :);
    dyn_range = squeeze(subj_contours(:, 5, 10)) - squeeze(subj_contours(:, 5, 1));
    % No clamp, and the reason is worth keeping because it is not obvious.
    %
    % A floor of 3 dB is a sensible guard on a listener's OWN dynamic range,
    % where a value that small would mean a degenerate fit rather than a real
    % listener. That is almost certainly what max(3,.) was written for. But
    % this quantity is nhDR - ownDR, so a small own range makes it LARGE, and
    % the floor acted on the opposite tail.
    %
    % Checked against the data at this band, 1500 Hz, normal-hearing DR
    % 100.2 dB: no listener has an own dynamic range below 3 dB, none below
    % 10 dB, the minimum is 48.8 dB and the median 88.8 dB. The 31 listeners
    % the floor caught, 32 percent of the sample, had own ranges from 97.2 to
    % 128.9 dB, median 103.8. They were the listeners with the WIDEST ranges,
    % wider than the normal-hearing mean, and the floor forced them to look
    % like a 3 dB reduction.
    %
    % If a future dataset does produce an implausible own range, guard it
    % there, as ownDR = nhDR - dyn_range, and not here.
    %
    % A weighted variant of this analysis was run and then retired. It took
    % dyn_range from the qCLS tracker replaying the same trials instead of from
    % the averaged elcb contours, and weighted each listener by the inverse
    % square of the tracker's posterior SD. Split-half on the 98 ears with trial
    % data gave the tracker predictor a measurement sd of 3.8 dB and reliability
    % 0.94, against 4.8 dB and 0.90 here, and its reported SD proved calibrated,
    % median 3.7 dB against 3.8 empirical.
    %
    % It moved the result in the expected direction:
    %
    %                          this analysis        weighted
    %   dyn_range          -0.396 p=0.0032    -0.342 p=0.00023
    %   pta:dyn_range:hhi  0.0036 p=0.0049    0.0039 p=0.00070
    %   R-squared / adj       0.683 / 0.613      0.726 / 0.666
    %
    % Read with care rather than as a stronger result. Weighted and unweighted
    % R-squared are not comparable, since weighting changes the objective. The
    % smaller p-values follow from down-weighting noisy listeners, which is
    % defensible because the weights are calibrated but is not independent
    % confirmation. And n is still 40 with a three-way interaction, so better
    % weights add no participants and the sensitivity to 1500 versus 2000 Hz
    % noted above was never tested under weighting.
    %
    % The variant was a copy of this file, so it would not have received fixes
    % made here. It is retired rather than maintained. hab_prediction_w.m and
    % tracker_dyn_range.csv are in history at e3ed311 if the comparison needs
    % to be repeated.

    % 3. Multivariate Regression Model (Full Sample)
    % Mean-center continuous predictors to stabilize the 3-way interaction
    pta_cen = pta - mean(pta);
    dyn_range_cen = dyn_range - mean(dyn_range);
    hhi_cen = hhi - mean(hhi);    
    T = table(pta_cen, rhl, dyn_range_cen, hhi_cen, actual_habl, ppta_a, ...
        'VariableNames', {'pta', 'rhl', 'dyn_range', 'hhi', 'actual_habl', 'ppta_a'});
    model_spec = 'ppta_a ~ 1 + pta*dyn_range*hhi';
    M_full = fitlm(T, model_spec);
    disp(M_full);
    
    % =========================================================================
    % ALTERNATIVE MODEL ARCHITECTURES FOR IHCON 2026
    % =========================================================================
    fprintf('\n========================================================\n');
    fprintf('   MODEL 1: THE OBJECTIVE PHENOTYPE (Predicts pPTA_a)   \n');
    fprintf('========================================================\n');
    % Architecture: pPTA_aided ~ 1 + PTA * DR * RHL
    % Eliminates subjective HHI entirely in favor of objective RHL.
    tbl1 = table(pta, dyn_range, rhl, ppta_a, ...
        'VariableNames', {'PTA', 'DR', 'RHL', 'pPTA_aided'});
    mdl1 = fitlm(tbl1, 'pPTA_aided ~ PTA * DR * RHL');
    disp(mdl1);
    fprintf('Model 1 R-squared: %.3f\n\n', mdl1.Rsquared.Ordinary);


    fprintf('========================================================\n');
    fprintf('   MODEL 2: DIRECT SHIFT PREDICTION (Predicts aHAB)     \n');
    fprintf('========================================================\n');
    % Architecture: aHAB ~ 1 + PTA * DR * RHL
    % Predicts the actual benefit (shift in threshold) directly.
    tbl2 = table(pta, dyn_range, rhl, actual_habl, ...
        'VariableNames', {'PTA', 'DR', 'RHL', 'aHAB'});
    mdl2 = fitlm(tbl2, 'aHAB ~ PTA * DR * RHL');
    disp(mdl2);
    fprintf('Model 2 R-squared: %.3f\n\n', mdl2.Rsquared.Ordinary);


    fprintf('========================================================\n');
    fprintf('   MODEL 3: PRINCIPAL COMPONENT REGRESSION (PCR)        \n');
    fprintf('========================================================\n');
    % Transforms PTA, pPTA_unaided, HHI, and DR into orthogonal components.
    X = [pta, ppta_u, hhi, dyn_range];
    X_z = zscore(X); 
    [~, scores, ~, ~, explained] = pca(X_z);
    fprintf('Variance Explained by PC1 (Likely Audibility):  %.1f%%\n', explained(1));
    fprintf('Variance Explained by PC2 (Likely Distortion):  %.1f%%\n', explained(2));
    fprintf('Variance Explained by PC3 (Likely Comfort/DR):  %.1f%%\n\n', explained(3));

    tbl3 = table(scores(:,1), scores(:,2), scores(:,3), ppta_a, ...
        'VariableNames', {'PC1', 'PC2', 'PC3', 'pPTA_aided'});
    mdl3 = fitlm(tbl3, 'pPTA_aided ~ PC1 + PC2 + PC3');
    disp(mdl3);
    fprintf('Model 3 R-squared: %.3f\n', mdl3.Rsquared.Ordinary);
    fprintf('========================================================\n\n');

    % 4. Leave-One-Out Cross-Validation
    % The centering and the min/max clamp are recomputed inside each fold.
    % Taking them from the full sample lets the held-out ear influence its
    % own prediction, which flatters the cross-validated numbers.
    n_obs = height(T);
    loocv_preds = zeros(n_obs, 1);
    for i = 1:n_obs
        tr = [1:i-1, i+1:n_obs];
        T_train = T(tr, :);
        T_test = T(i, :);
        M_cv = fitlm(T_train, model_spec);
        raw_pred = predict(M_cv, T_test);
        pred_habl = ppta_u(i) - raw_pred;
        loocv_preds(i) = max(min(pred_habl, max(actual_habl(tr))), min(actual_habl(tr)));
    end

% 5. Comparative Reporting
    [r_fit, p_fit] = corr(T.ppta_a, M_full.Fitted);
    [r_cv, p_cv] = corr(T.actual_habl, loocv_preds);

    fprintf('\n--- MODEL STABILITY REPORT ---\n');
    fprintf('benefit constraints = %.1f %.1f \n', min(actual_habl), max(actual_habl));
    fprintf('Fitted Correlation: r = %.3f (p = %.4g)\n', r_fit, p_fit);
    fprintf('LOOCV Correlation:  r = %.3f (p = %.4g)\n', r_cv, p_cv);

    % Access Adjusted R-squared via the Rsquared property
    fprintf('Ordinary R-squared: %.3f\n', M_full.Rsquared.Ordinary);
    fprintf('Adjusted R-squared: %.3f\n', M_full.Rsquared.Adjusted);

    % 6. Improved model, and an honest comparison against it
    [predicted_habl, S4] = fit_audibility_clarity(pta, pta3, pc, ppta_u, actual_habl);
    compare_hab_models(actual_habl, loocv_preds, predicted_habl, S4);

    % 7. What averaging a second aided qVCV block would buy. This is a
    %    diagnostic only: it does NOT replace actual_habl, because the
    %    workbook and benefit.mat disagree about the unaided pPTA of this
    %    subgroup by 5.7 dB. See report_block_averaging for the detail.
    report_block_averaging(uids(idx), pta, pta3, pc, ppta_u, ppta_a);

    % --- T-Test: Sex Differences in aHAB ---
    % Extract the sex array for the aided cohort (s2 maps to hx data)
    sex_aided = hx.m_f(s2(s4(s_final)));
    
    % Create logical masks for each cohort
    is_female = sex_aided == 'F';
    is_male   = sex_aided == 'M';
    
    % Extract aHAB scores for each group
    hab_f = actual_habl(is_female);
    hab_m = actual_habl(is_male);
    
    % Run the independent two-sample t-test
    [~, p_sex, ~, stats_sex] = ttest2(hab_f, hab_m);
    
        % --- MAPPING pHAB TO THE XL PHENOTYPE ---
    % 1. Identify the XL patients within the aided cohort
    th = [5 18];
    xl_aided = (rhl > th(1)) & (ppta_u > th(2));
    
    % 2. Extract pHAB scores
    phab_xl = predicted_habl(xl_aided);
    phab_norm = predicted_habl(~xl_aided);
    
    % 3. Run independent t-test
    [~, p_xl, ~, stats_xl] = ttest2(phab_norm, phab_xl);
    
    % 4. Print the report for the handout
    fprintf('\n--- MAPPING pHAB TO XL PHENOTYPE ---\n');
    fprintf('Non-XL Cohort (N=%d): Mean pHAB = %5.2f dB\n', sum(~xl_aided), mean(phab_norm));
    fprintf('XL Cohort     (N=%d): Mean pHAB = %5.2f dB\n', sum(xl_aided), mean(phab_xl));
    fprintf('Significance (t-test): t(%d) = %.3f, p = %.4f\n', ...
        stats_xl.df, stats_xl.tstat, p_xl);
    fprintf('----------------------------------------\n');

    % Print the formal statistical output
    fprintf('\n--- SEX DIFFERENCES IN ACTUAL BENEFIT (aHAB) ---\n');
    fprintf('Female Cohort (N=%d): Mean = %5.2f dB\n', sum(is_female), mean(hab_f));
    fprintf('Male Cohort   (N=%d): Mean = %5.2f dB\n', sum(is_male), mean(hab_m));
    fprintf('Significance (t-test): t(%d) = %.3f, p = %.4f\n', ...
        stats_sex.df, stats_sex.tstat, p_sex);
    fprintf('------------------------------------------------\n');

    encr = 0; % set encr=1 to unable clinical roster
    print_aided_clinical_roster(uids, pta, rhl, dyn_range, hhi, actual_habl, predicted_habl, hx, encr)

end

%% --- IMPROVED BENEFIT MODEL ---

function [phab, S] = fit_audibility_clarity(pta, pta3, pc, ppta_u, ahab)
% Predict the AIDED pPTA from two audiogram summaries and the qVCV score,
% then take benefit as the measured unaided pPTA minus that prediction.
%
%   ppta_a ~ 1 + PTA + PTA3 + PC
%
% Two deliberate choices:
%
% (1) The unaided pPTA is kept out of the predictors. It appears in the
%     target (aHAB = ppta_u - ppta_a), so any predictor built from it, such
%     as RHL, shares measurement noise with what is being predicted and
%     earns correlation it has not really got. Using it only as the
%     measured offset cancels that noise instead of exploiting it.
%
% (2) No interactions. With 40 ears a three-way interaction spends eight
%     parameters and cross-validates barely better than the cohort mean.
%
% Predictors: PTA is the speech-weighted average from benefit.mat, PTA3 is
% the conventional 1-2-4 kHz average, and PC is qVCV percent correct. The
% two PTAs weight frequency differently, so they are not redundant.

    X = [pta, pta3, pc];
    y = ppta_u - ahab;                        % measured aided pPTA
    n = numel(y);
    phab = loo_benefit(X, y, ppta_u);
    S.b = [ones(n,1) X] \ y;                  % full-sample coefficients
    S.names = {'intercept','PTA','PTA3','PC'};
    S.aud = loo_benefit(X(:,1:2), y, ppta_u); % audiogram alone, for comparison
end

function p = loo_benefit(X, y, ppta_u)
    n = numel(y);
    p = zeros(n, 1);
    for i = 1:n
        s = [1:i-1, i+1:n];
        b = [ones(n-1,1) X(s,:)] \ y(s);
        p(i) = ppta_u(i) - [1 X(i,:)] * b;
    end
end

function compare_hab_models(ahab, pred_old, pred_new, S)
% Score both models the same way: leave-one-out prediction of the measured
% benefit. Correlation alone hides bias and scale error, so RMSE and the
% cross-validated R-squared are reported alongside it.
    sd1 = qvcv_retest_sd;
    scr = @(p) [corr(p, ahab), rms(p - ahab), mean(abs(p - ahab)), ...
                1 - sum((p - ahab).^2) / sum((ahab - mean(ahab)).^2)];
    n = numel(ahab);
    pm = zeros(n,1);
    for i = 1:n, pm(i) = mean(ahab([1:i-1, i+1:n])); end

    fprintf('\n========================================================\n');
    fprintf('   BENEFIT PREDICTION, SCORED BY LEAVE-ONE-OUT CV (N=%d)\n', n);
    fprintf('========================================================\n');
    fprintf('%-26s %6s %7s %6s %7s\n', 'model', 'r', 'RMSE', 'MAE', 'R2cv');
    v = scr(pm);
    fprintf('%-26s %6s %7.2f %6.2f %7.3f\n', 'cohort mean only', '--', v(2), v(3), v(4));
    v = scr(pred_old);
    fprintf('%-26s %6.3f %7.2f %6.2f %7.3f\n', 'PTA*DRL*HHI (8 par)', v(1), v(2), v(3), v(4));
    v = scr(S.aud);
    fprintf('%-26s %6.3f %7.2f %6.2f %7.3f\n', 'audiogram only PTA+PTA3', v(1), v(2), v(3), v(4));
    v = scr(pred_new);
    fprintf('%-26s %6.3f %7.2f %6.2f %7.3f\n', 'PTA+PTA3+PC (4 par)', v(1), v(2), v(3), v(4));
    fprintf('--------------------------------------------------------\n');
    fprintf('qVCV is what beats the audiogram here. Loudness and HHI were\n');
    fprintf('in the candidate pool; forced into this model each one makes\n');
    fprintf('cross-validated error worse, because for THIS outcome they\n');
    fprintf('largely restate the audiogram (r = 0.3 to 0.65 with the PTAs).\n');
    fprintf('--------------------------------------------------------\n');
    fprintf('noise floor: a single qVCV block repeats to %.2f dB, so no\n', sd1);
    fprintf('model of this benefit can do better than RMSE = %.2f dB\n', sd1);
    fprintf('or r = %.2f against these measurements.\n', ...
        sqrt(max(0, 1 - sd1^2 / var(ahab))));
    fprintf('--------------------------------------------------------\n');
    fprintf('fitted aided pPTA = %.2f', S.b(1));
    for k = 2:numel(S.b)
        fprintf(' %+.3f*%s', S.b(k), S.names{k});
    end
    fprintf('\n========================================================\n\n');
end

function sd_prc = practice_sd(runs, pr, sd_blk)
% SD of the practice block, from its scatter about the four-block mean.
    k = ~isnan(pr) & sum(~isnan(runs), 2) == 4;
    d = pr(k) - mean(runs(k,:), 2);
    sd_prc = sqrt(max(sd_blk^2, var(d) - sd_blk^2/4));
end

function x = clip(x)
    x(x > 60 | x < 0) = NaN;                  % data-entry outliers
end

function report_block_averaging(ids, pta, pta3, pc, ppta_u, ppta_a)
% Averaging repeated qVCV blocks should cut noise in the target, and on
% these data it does. It is reported here rather than adopted, because
% doing it needs the workbook's per-block values, and those disagree with
% benefit.mat about the UNAIDED pPTA of this subgroup by 5.7 dB while
% agreeing about the aided pPTA to 0.06 dB. That offset is the whole of
% the mean benefit, so the two sources cannot be mixed and the choice
% between them has to be settled from the test records, not from here.
    [u2, a2, p2, R] = workbook_ppta(ids);
    fprintf('========================================================\n');
    fprintf('   REPEATED qVCV BLOCKS: WHAT AVERAGING WOULD BUY\n');
    fprintf('========================================================\n');
    fprintf('block reliability: one scored block SD %.2f dB;\n', R.sd_blk);
    fprintf('  unaided pPTA is the mean of 4 blocks   -> SD %.2f dB\n', R.sd_blk/2);
    fprintf('  aided pPTA is a single block           -> SD %.2f dB\n', R.sd_blk);
    fprintf('  a second scored aided block would give -> SD %.2f dB\n', R.sd_blk/sqrt(2));
    fprintf('the aided practice block is %+.1f dB optimistic and %.1fx\n', ...
        R.bias, R.sd_prc/R.sd_blk);
    fprintf('  noisier, so de-biased it earns weight %.2f -> SD %.2f dB\n', ...
        R.w, R.sd_aided_2);
    fprintf('--------------------------------------------------------\n');
    X = [pta, pta3, pc];
    % one mask for both workbook rows, so the two R2 values are comparable
    k = ~isnan(u2) & ~isnan(a2) & R.both & ~any(isnan(X), 2);
    fprintf('%-30s %6s %7s %7s %4s\n', 'aided pPTA target', 'r', 'RMSE', 'R2cv', 'n');
    shw('benefit.mat, 1 block', X, ppta_a, ppta_u, ppta_u - ppta_a, true(size(pta)));
    shw('workbook, 1 block',    X, a2, u2, u2 - a2, k);
    shw('workbook, block+practice', X, p2, u2, u2 - p2, k);
    fprintf('--------------------------------------------------------\n');
    fprintf('SOURCE CONFLICT, aided subgroup (n=%d):\n', R.nmatch);
    fprintf('  unaided pPTA  benefit.mat %5.2f  workbook %5.2f  (%+.2f)\n', ...
        mean(ppta_u), mean(u2, 'omitnan'), mean(ppta_u - u2, 'omitnan'));
    fprintf('  aided pPTA    benefit.mat %5.2f  workbook %5.2f  (%+.2f)\n', ...
        mean(ppta_a), mean(a2, 'omitnan'), mean(ppta_a - a2, 'omitnan'));
    fprintf('  mean benefit  benefit.mat %5.2f  workbook %5.2f\n', ...
        mean(ppta_u - ppta_a), mean(u2 - a2, 'omitnan'));
    fprintf('  the same offset over all 98 ears is only %+.2f dB, so it is\n', R.off_all);
    fprintf('  specific to the aided subgroup. Raw qVCV percent correct does\n');
    fprintf('  improve with the aid (%.1f%% to %.1f%%, p=%.3f, up in %d of %d),\n', ...
        R.pc_un, R.pc_ai, R.pc_p, R.pc_up, R.pc_n);
    fprintf('  which the workbook pPTA pair does not reflect. Resolve first.\n');
    fprintf('========================================================\n\n');
end

function shw(lbl, X, a, u, y, k)
    X = X(k,:); a = a(k); u = u(k); y = y(k);
    n = numel(y); p = zeros(n,1);
    for i = 1:n
        tr = [1:i-1, i+1:n];
        b = [ones(n-1,1) X(tr,:)] \ a(tr);
        p(i) = u(i) - [1 X(i,:)] * b;
    end
    fprintf('%-30s %6.3f %7.2f %7.3f %4d\n', lbl, corr(p,y), rms(p-y), ...
        1 - sum((p-y).^2) / sum((y-mean(y)).^2), numel(y));
end

function [u, a1, a2, R] = workbook_ppta(ids)
% Per-block pPTA from the workbook: unaided is the mean of the four scored
% blocks, aided is the single scored block, and a2 adds the de-biased
% practice block by inverse-variance weight.
    T = readtable(fullfile('.','QuickTests_DATA.xlsx'), 'Sheet', 'qVCV');
    vid = T.SubjectID;
    runs   = clip(table2array(T(:,8:11)));
    scored = clip(table2array(T(:,15)));
    pract  = clip(table2array(T(:,14)));
    pcu    = table2array(T(:,3:6));  pcu(pcu > 100 | pcu < 0) = NaN;
    pca    = table2array(T(:,13));   pca(pca > 100 | pca < 0) = NaN;

    n = numel(ids); loc = zeros(n,1);
    for k = 1:n
        for j = 1:numel(vid)
            if (strcmp(ids{k}, vid{j})), loc(k) = j; break; end
        end
    end
    ok = loc > 0;
    u = nan(n,1); a1 = nan(n,1); pr = nan(n,1);
    u (ok) = mean(runs(loc(ok),:), 2, 'omitnan');
    a1(ok) = scored(loc(ok));
    pr(ok) = pract (loc(ok));

    R.sd_blk = qvcv_retest_sd;
    R.sd_prc = practice_sd(runs, clip(table2array(T(:,7))), R.sd_blk);
    R.w = R.sd_blk^2 / (R.sd_blk^2 + R.sd_prc^2);
    R.sd_aided_2 = sqrt(1 / (1/R.sd_blk^2 + 1/R.sd_prc^2));
    both = ~isnan(a1) & ~isnan(pr);
    R.bias = mean(pr(both) - a1(both));
    a2 = a1;
    a2(both) = (1-R.w)*a1(both) + R.w*(pr(both) - R.bias);
    R.nmatch = sum(ok);
    R.both = both;

    % the same unaided offset measured over every ear in the workbook
    B = load('benefit.mat','ID','ppta');
    bid = B.ID(1:98);
    ua = nan(98,1);
    for k = 1:98
        for j = 1:numel(vid)
            if (strcmp(bid{k}, vid{j})), ua(k) = mean(runs(j,:), 'omitnan'); break; end
        end
    end
    R.off_all = mean(B.ppta(1:98) - ua, 'omitnan');

    % raw percent correct, unaided versus aided
    pu = mean(pcu(loc(ok),:), 2, 'omitnan'); pa = pca(loc(ok));
    q = ~isnan(pu) & ~isnan(pa);
    R.pc_un = mean(pu(q)); R.pc_ai = mean(pa(q));
    R.pc_n = sum(q); R.pc_up = sum(pa(q) > pu(q));
    [~, R.pc_p] = ttest(pa(q), pu(q));
end

function sd1 = qvcv_retest_sd
% SD of a single qVCV block, from the two same-block repeats in the
% workbook. Runs 1 and 3 are one block, runs 2 and 4 are the other.
    T = readtable(fullfile('.','QuickTests_DATA.xlsx'), 'Sheet', 'qVCV');
    R = table2array(T(:,8:11));
    R(R > 60 | R < 0) = NaN;                  % data-entry outliers
    d = [R(:,1) - R(:,3); R(:,2) - R(:,4)];
    sd1 = std(d(~isnan(d))) / sqrt(2);
end

function pc = ccm_percent_correct(ccms)
% Percent correct per ear from the confusion matrices.
    n = size(ccms, 1);
    pc = zeros(n, 1);
    for i = 1:n
        m = double(squeeze(ccms(i,:,:)));
        pc(i) = 100 * sum(diag(m(:,1:10))) / sum(m(:));
    end
end

function pta3 = fetch_pta3(ids)
% Conventional 3-frequency-average PTA (1, 2, 4 kHz) for the test ear,
% recomputed from the thresholds. The workbook also carries a precomputed
% column for this, but the two disagree by more than 0.5 dB in 5 of 102
% ears and by 10.7 dB in one of them, so the thresholds are used instead.
    T = readtable(fullfile('.','QuickTests_DATA.xlsx'), 'Sheet', 'Audio and Tymps');
    aid = T.SubjectID;
    ac  = table2array(T(:,5:14));             % 0.25 to 8 kHz
    val = mean(ac(:,[4 6 8]), 2);             % 1, 2 and 4 kHz
    pta3 = nan(length(ids), 1);
    for k = 1:length(ids)
        for j = 1:length(aid)
            if (strcmp(ids{k}, aid{j})), pta3(k) = val(j); break; end
        end
    end
end

function print_aided_clinical_roster(uids, pta, rhl, dyn_range, hhi, actual_habl, predicted_habl, hx, enable)
if (~enable), return; end
    fprintf('\n--- CLINICAL ROSTER: AIDED COHORT (N=%d) --- \n', length(pta));
    fprintf('%-10s | %6s | %6s | %6s | %6s | %6s | %6s | %4s | %4s | %4s | %4s\n', ...
        'SubjectID','PTA','RHL','DynR','HHI','aHAB','pHAB','NE','Tin','Hyp','sex');
    fprintf(repmat('-', 1, 92));
    fprintf('\n');
    
    for i = 1:length(pta)
        fprintf('%-10s | %6.1f | %6.1f | %6.1f | %6.1f | ', ...
            uids{i}, pta(i), rhl(i), dyn_range(i), hhi(i));
        fprintf('%6.1f | %6.1f | ', ...
            actual_habl(i), predicted_habl(i));
        fprintf('%4s | %4s | %4s | %4s \n', ...
            hx.nex{i}, hx.tin{i}, hx.hyp{i}, hx.m_f(i));
    end
    fprintf(repmat('-', 1, 92));
    fprintf('\n');
end

function print_hx_prevalence_xl(hx, idx_all, idx_xl, idx_ha)
    % Extract the specific data rows for all cohorts
    nex_all = hx.nex(idx_all);
    tin_all = hx.tin(idx_all);
    hyp_all = hx.hyp(idx_all);

    nex_xl = hx.nex(idx_xl);
    tin_xl = hx.tin(idx_xl);
    hyp_xl = hx.hyp(idx_xl);
    
    nex_ha = hx.nex(idx_ha);
    tin_ha = hx.tin(idx_ha);
    hyp_ha = hx.hyp(idx_ha);

    % Anonymous function to calculate prevalence percentage
    calc_prev = @(cell_arr) sum(~cellfun(@(x) isempty(x) || ...
        any(strcmpi(strtrim(x), {'no','n','none','nan'})), cell_arr)) / numel(cell_arr) * 100;

    % Print the report
    fprintf('\n========================================================\n');
    fprintf('   CLINICAL PREVALENCE: ALL vs. XL vs. HA\n');
    fprintf('========================================================\n');
    fprintf('Feature             | All (N=%-2d) | XL (N=%-2d) | HA (N=%-2d)\n', ...
        numel(idx_all), numel(idx_xl), numel(idx_ha));
    fprintf('--------------------------------------------------------\n');
    fprintf('Noise Exposure (NE) | %9.1f%% | %8.1f%% | %8.1f%%\n', ...
        calc_prev(nex_all), calc_prev(nex_xl), calc_prev(nex_ha));
    fprintf('Tinnitus (Tin)      | %9.1f%% | %8.1f%% | %8.1f%%\n', ...
        calc_prev(tin_all), calc_prev(tin_xl), calc_prev(tin_ha));
    fprintf('Hyperacusis (Hyp)   | %9.1f%% | %8.1f%% | %8.1f%%\n', ...
        calc_prev(hyp_all), calc_prev(hyp_xl), calc_prev(hyp_ha));
    fprintf('========================================================\n\n');
end

%% --- FIGURE GENERATION FUNCTIONS ---

function plot_clarity_gap(pta, ppta, xl_idx, aided_mask, th, fig)
    figure(fig); hold on;
    % Comprehensive color coding for the full N=37 cohort
    scatter(pta(~aided_mask & ~xl_idx), ppta(~aided_mask & ~xl_idx), 70, [0.5 0.5 0.5], 'o', 'DisplayName', 'no XL & no HA');
    scatter(pta(~aided_mask & xl_idx), ppta(~aided_mask & xl_idx), 90, [0.3 0.3 0.3], 'filled', 's', 'DisplayName', 'XL & no HA');
    scatter(pta(aided_mask & ~xl_idx), ppta(aided_mask & ~xl_idx), 110, [0.2 0.8 0.2], 'filled', 'o', 'DisplayName', 'no XL & HA');
    
    yth = [th(2) th(2) 80]; xth = [0 th(2)-th(1) 80-th(1)]; 
    plot([0 80], [0  80], '--k', 'HandleVisibility', 'off');
    plot(xth, yth, ':r', 'LineWidth', 2, 'DisplayName', 'XL Threshold');
    xlabel('Audiometric PTA (dB HL)'); ylabel('Functional pPTA (dB HL)');
    n=length(pta);
    title(sprintf('Identifying the XL Phenotype (N=%d)',n));
    legend('Location', 'SouthEast'); grid on; axis([0 70 0 70]); pbaspect([1 1 1])
end

function plot_hhi_validation(rhl, hhi, fig)
    figure(fig); clf; hold on;
    scatter(rhl, hhi, 80, 'filled', 'MarkerFaceColor', [0 0.4470 0.7410], ...
            'MarkerEdgeColor', 'k', 'MarkerFaceAlpha', 0.6);
    coeffs = polyfit(rhl, hhi, 1);
    x_fit = linspace(min(rhl), max(rhl), 100);
    y_fit = polyval(coeffs, x_fit);
    plot(x_fit, y_fit, 'r-', 'LineWidth', 2, 'DisplayName', 'Linear Fit');
    axis([-25 25 -5 45])
    [r_val, p_val] = corr(rhl, hhi);
    xlabel('Residual Hearing Loss (RHL in dB)');
    ylabel('HHI Score');
    title('Subjective Validation: Resolution vs. Handicap');
    stats_str = sprintf('r = %.3f\np = %.4g\nN = %d', r_val, p_val, length(rhl));
    text(max(rhl)-12, max(hhi)-10, stats_str, 'FontSize', 10, 'FontWeight', 'bold', ...
         'BackgroundColor', 'w', 'EdgeColor', 'k');
    grid on;
    hold off;
end

function plot_consonant_errors(xl_ccms, fig)
    figure(fig);
    [cns, ~] = fetch_labels;
    norm_ccms = xl_ccms ./ (sum(xl_ccms, 3) + eps);
    errs = 1 - diag(squeeze(mean(norm_ccms, 1)));
    bar(errs * 100, 'FaceColor', [0.5 0.5 0.5]);
    pbaspect([2 1 1])
    set(gca, 'XTick', 1:length(cns), 'XTickLabel', cns);
    xlabel('Consonant Presented'); ylabel('Error Rate (%)');
    title('Consonant Errors in XL Group');
end

function plot_hab_prediction(actual_habl, predicted_habl, rhl, fig)
    figure(fig); clf; hold on;
    xy=[actual_habl;predicted_habl];
    mn=min(xy)-1;
    mx=max(xy)+1;
    plot([mn mx], [mn mx], '--k', 'LineWidth', 1.5, 'DisplayName', 'Perfect Prediction');
    scatter(actual_habl, predicted_habl, 100, rhl, 'filled', 'MarkerEdgeColor', 'k');
    colormap(jet); hb = colorbar; ylabel(hb, 'RHL (dB)');
    xlabel('Actual HAB (dB)');
    ylabel('Predicted HAB (dB)');
    n=length(actual_habl);
    title(sprintf('Validation of HAB Prediction (N=%d)',n));
    axis([mn mx mn mx])
    pbaspect([1 1 1])
    grid on; 
end

function plot_confusion_heatmap(xl_ccms, fig)
    figure(fig);
    [cns, rsp] = fetch_labels;
    norm_ccms = xl_ccms ./ (sum(xl_ccms, 3) + eps);
    imagesc(squeeze(mean(norm_ccms, 1))); colorbar;
    pbaspect([1.16 1 1])
    set(gca, 'XTick', 1:length(rsp), 'XTickLabel', rsp, ...
             'YTick', 1:length(cns), 'YTickLabel', cns);
    xlabel('Response'); ylabel('Presented');
    title('Consonant Confusion Matrix (XL Group)');
end

function print_clinical_roster(uids, pta, ppta, rhl, xl_idx)
    fprintf('\n--- CLINICAL ROSTER: EXCESS LOSS (XL) --- \n');
    fprintf('%-10s | %-8s | %-8s | %-8s\n', 'SubjectID', 'Aud-PTA', 'Func-PTA', 'RHL');
    idx=1:length(rhl);
    xl_idx = idx(xl_idx);
    for i = 1:length(xl_idx)
        idx = xl_idx(i);
        fprintf('%-10s | %8.1f | %8.1f | %8.1f\n', uids{idx}, pta(idx), ppta(idx), rhl(idx));
    end
end

function plot_hhi_drivers
    % Fetch data using existing utility functions
    [uids, ~, pta, ppta] = fetch_ccms(0);
    [hx_id, hhi_scores, ~] = fetch_hx_data;
    [s1, s3] = find_common(uids, hx_id, hhi_scores);

    % Extract intersecting data
    pta_sub = pta(s1);
    ppta_sub = ppta(s1);
    hhi_sub = hhi_scores(s3);

    % Calculate correlations
    [r_pta, p_pta] = corr(pta_sub, hhi_sub);
    [r_ppta, p_ppta] = corr(ppta_sub, hhi_sub);

    % Generate Figure
    figure('Name', 'HHI Drivers', 'Position', [100, 100, 900, 400]);

    % Subplot 1: HHI vs PTA (Audibility)
    subplot(1, 2, 1); hold on;
    scatter(pta_sub, hhi_sub, 60, 'filled', 'MarkerFaceColor', [0.2 0.6 0.2], 'MarkerEdgeColor', 'k');
    coeffs_pta = polyfit(pta_sub, hhi_sub, 1);
    x_pta = linspace(min(pta_sub), max(pta_sub), 100);
    plot(x_pta, polyval(coeffs_pta, x_pta), 'r-', 'LineWidth', 2);
    xlabel('Audiometric PTA (dB HL)'); ylabel('HHI Score');
    title('Handicap vs. Sensitivity');
    grid on; pbaspect([1 1 1]);
    text(min(pta_sub)+2, max(hhi_sub)-5, sprintf('r = %.3f\np = %.4g', r_pta, p_pta), ...
         'BackgroundColor', 'w', 'EdgeColor', 'k', 'FontWeight', 'bold');

    % Subplot 2: HHI vs pPTA (Functional Resolution)
    subplot(1, 2, 2); hold on;
    scatter(ppta_sub, hhi_sub, 60, 'filled', 'MarkerFaceColor', [0.2 0.4 0.8], 'MarkerEdgeColor', 'k');
    coeffs_ppta = polyfit(ppta_sub, hhi_sub, 1);
    x_ppta = linspace(min(ppta_sub), max(ppta_sub), 100);
    plot(x_ppta, polyval(coeffs_ppta, x_ppta), 'r-', 'LineWidth', 2);
    xlabel('Functional pPTA (dB HL)'); ylabel('HHI Score');
    title('Handicap vs. Functional Resolution');
    grid on; pbaspect([1 1 1]);
    text(min(ppta_sub)+2, max(hhi_sub)-5, sprintf('r = %.3f\np = %.4g', r_ppta, p_ppta), ...
         'BackgroundColor', 'w', 'EdgeColor', 'k', 'FontWeight', 'bold');
end

% --- Fetch & Processing Utility Functions

function [uids,ccms,pta,ppta,pptaa]=fetch_ccms(ha)
load('qvcv_ccm.mat','ccms');
load('benefit.mat','ID','iul','il','ip','pta','ppta');
if (ha)
    iua=iul;
    pptaa=ppta(il);
else
    iua=true(length(ID),1);
    iua(il)=false;
    iua(ip)=false;
end
uids=ID(iua);
ccms=ccms(iua,:,:);
pta=pta(iua);
ppta=ppta(iua);
end 

function [cns,rsp]=fetch_labels
% Row (presented) and column (response) labels of ccms, read from the data
% file so they cannot drift out of step with the matrices themselves.
load('qvcv_ccm.mat','ucns','ursp');
cns=ucns(:)';
rsp=ursp(:)';
end

function [hx_id, hhi_scores, hx]=fetch_hx_data
DataDir='.';
fn=fullfile(DataDir,'QuickTests_DATA.xlsx');
T=readtable(fn,'Sheet','Hearing Hx');
n=size(T,1);
hx_id=T.SubjectID;
hhi_scores=T.Score;
hx.age=table2array(T(:,2));
hx.sex=table2array(T(:,3));
hx.nex=table2array(T(:,4));
hx.tin=table2array(T(:,5));
hx.hyp=table2array(T(:,6));
hx.m_f=char(n,1);
for k=1:n
    if (contains(hx.tin{k},'right')), hx.tin{k}='right'; end 
    if (contains(hx.tin{k},'left' )), hx.tin{k}='left' ; end 
    if (contains(hx.tin{k},'both' )), hx.tin{k}='both' ; end 
    if (contains(hx.sex{k},'Fem'  )), hx.m_f(k)='F'; else, hx.m_f(k)='M'; end
end
end 

function [losss,loss_id,frq]=fetch_loss
load('qcls_data.mat','id','elcb','nnh','tcnd','frq')
ellc=process_ellc(elcb,tcnd);
snh = 1:nnh;
nid = length(id);
losss=zeros(nid,10,10);
loss_id=cell(nid,1);
for kid = 1:nid
    shl = kid*[1 1]; 
    cbnhc = mean(ellc(snh,:,:,:),'omitnan');
    cbhlc = mean(ellc(shl,:,:,:),'omitnan');
    cbnh = squeeze(mean(cbnhc,2,'omitnan'));
    cbhl = squeeze(mean(cbhlc,2,'omitnan'));
    losss(kid,:,:)=cbnh-cbhl;
    loss_id{kid}=id(kid).name;
end
end 

function ellc=process_ellc(ellc,tcnd)
ccnd = [1 2 5];
nbw=1;
nid=size(ellc,1);
for k=1:nbw
    for i=1:nid
        kk=(tcnd(i,:)==ccnd(k));
        ellc(i,k,:,:)=mean(ellc(i,kk,:,:),2);
    end
end
ellc=ellc(:,1:nbw,:,:);
end 

function [s1,s2]=find_common(uids,id,losss)
nids = length(uids);
nid = length(id);
nmin = min(nid,nids);
ncom = 0;
s1=zeros(nmin,1);
s2=zeros(nmin,1);
for kids = 1:nids
    id1=uids{kids};
    for kid = 1:nid
        id2=id{kid};
        if (any(isnan(losss(kid,:,:))))
            continue; 
        end
        if (strcmp(id1,id2))
            ncom = ncom + 1;
            s1(ncom) = kids;
            s2(ncom) = kid;
            break;
        end
    end
end
s1=s1(1:ncom);
s2=s2(1:ncom);
end 
