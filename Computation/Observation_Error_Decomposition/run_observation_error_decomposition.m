function summary = run_observation_error_decomposition()

analysisRoot = fileparts(mfilename('fullpath'));
root = fileparts(analysisRoot);
inputPath = fullfile(root,'results','midas','predictions.csv');
metadataPath = fullfile(root,'reference','midas_transfer','metadata.csv');
outputPath = fullfile(analysisRoot, 'Results');
prediction = readtable(inputPath, 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');
geometry = readtable(metadataPath, 'TextType', 'string', ...
    'VariableNamingRule', 'preserve');

prediction=prediction(prediction.test_id=="M10" & prediction.variant=="primary",:);
geometry=geometry(geometry.test_id=="M10",:);
assert(height(prediction) == 18, 'Expected 18 M10 prediction rows.');
assert(height(geometry) == 1 && geometry.test_id == "M10", ...
    'Expected one M10 sensor geometry.');
assert(all(prediction.test_id == "M10") && ...
    all(prediction.variant == "primary") && ...
    all(prediction.exponent == 0.5) && all(prediction.status == "ok"), ...
    'Unexpected prediction configuration.');
assert(all(ismember(prediction.model, ["M0", "M1"])), ...
    'Unexpected model label.');

a1 = geometry.a1_m;
a2 = geometry.a2_m;
assert(isfinite(a1) && isfinite(a2) && a1 > a2 && a2 > 0, ...
    'Sensor heights must satisfy a1 > a2 > 0.');
w1 = a2 / (a2-a1);
w2 = -a1 / (a2-a1);
mappingTolerance = 1e-12;
mseTolerance = 1e-12;
models = ["M0"; "M1"];
summaryValues = zeros(2, 14);
targetValues = cell(2, 1);

for k = 1:numel(models)
    rows = sortrows(prediction(prediction.model == models(k), :), 'target_index');
    assert(height(rows) == 9 && isequal(rows.target_index, (1:9)'), ...
        'Each model must supply targets 1 through 9 exactly once.');
    response = rows{:, {'lvdt1_m', 'lvdt2_m', 'observed_v0_m', ...
        'predicted_lvdt1_m', 'predicted_lvdt2_m', 'predicted_v0_m'}};
    assert(all(isfinite(response), 'all'), 'Nonfinite response value.');
    e1 = rows.predicted_lvdt1_m - rows.lvdt1_m;
    e2 = rows.predicted_lvdt2_m - rows.lvdt2_m;
    ev = rows.predicted_v0_m - rows.observed_v0_m;
    mapped = w1*e1 + w2*e2;
    firstSquares = w1^2 * e1.^2;
    secondSquares = w2^2 * e2.^2;
    crossProducts = 2*w1*w2 * e1.*e2;
    firstTerm = mean(firstSquares);
    secondTerm = mean(secondSquares);
    crossTerm = mean(crossProducts);
    directMSE = mean(ev.^2);
    expandedMSE = firstTerm + secondTerm + crossTerm;
    mappingError = max(abs(ev-mapped));
    mseError = abs(directMSE-expandedMSE);
    assert(mappingError <= mappingTolerance, 'Target error map did not close.');
    assert(mseError <= mseTolerance, 'Mean-square decomposition did not close.');
    summaryValues(k,:) = [9, a1, a2, w1, w2, mean(e1.^2), mean(e2.^2), ...
        firstTerm, secondTerm, crossTerm, directMSE, sqrt(directMSE), ...
        mappingError, mseError];
    targetValues{k} = [rows.target_index, rows.force_fraction, e1, e2, ev, ...
        mapped, ev-mapped, firstSquares, secondSquares, crossProducts, ev.^2];
end

left = sortrows(prediction(prediction.model == "M0", :), 'target_index');
right = sortrows(prediction(prediction.model == "M1", :), 'target_index');
commonColumns = {'target_index','force_fraction','H_N','lvdt1_m', ...
    'lvdt2_m','observed_v0_m'};
assert(isequal(left{:,commonColumns}, right{:,commonColumns}), ...
    'M0 and M1 must share observations and target loads.');

names = {'targets','a1_m','a2_m','w1','w2','lvdt1_MSE_m2','lvdt2_MSE_m2', ...
    'weighted_first_MSE_m2','weighted_second_MSE_m2', ...
    'signed_cross_product_term_m2','reconstructed_MSE_m2','RMSE_m', ...
    'map_max_absolute_discrepancy_m','MSE_identity_absolute_discrepancy_m2'};
summary = [table(models, 'VariableNames', {'model'}), ...
    array2table(summaryValues, 'VariableNames', names)];
if ~isfolder(outputPath)
    mkdir(outputPath);
end
write_numeric_csv(fullfile(outputPath,'Error_decomposition.csv'), ...
    [{'model'}, names], models, summaryValues);
targetNames = {'model','target_index','force_fraction','lvdt1_error_m', ...
    'lvdt2_error_m','mudline_error_m','mapped_mudline_error_m', ...
    'map_difference_m','weighted_lvdt1_square_m2', ...
    'weighted_lvdt2_square_m2','signed_cross_product_m2', ...
    'direct_mudline_square_m2'};
write_numeric_csv(fullfile(outputPath,'Target_errors.csv'), targetNames, ...
    [repmat(models(1),9,1); repmat(models(2),9,1)], vertcat(targetValues{:}));

end

function write_numeric_csv(path, headers, labels, numbers)

[fid, message] = fopen(path, 'w', 'n', 'UTF-8');
assert(fid >= 0, 'Cannot open output file. %s', message);
closeFile = onCleanup(@() fclose(fid));
fprintf(fid, '%s\n', strjoin(headers, ','));
for row = 1:size(numbers,1)
    fprintf(fid, '%s', char(labels(row)));
    fprintf(fid, ',%.17g', numbers(row,:));
    fprintf(fid, '\n');
end
end
