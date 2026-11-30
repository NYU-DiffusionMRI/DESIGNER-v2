function report = generate_smi_priors(output_dir,source_dir,seed)
%GENERATE_SMI_PRIORS Save the Gaussian SMI priors with nonnegative fractions.
%   generate_smi_priors(OUTPUT_DIR) generates both priors from scratch.
%   generate_smi_priors(OUTPUT_DIR,SOURCE_DIR) keeps existing samples and
%   redraws only invalid (f,fw) pairs using the original Gaussian recipe.
%   All other columns and valid pairs are preserved; the noFW file is copied
%   unchanged. SOURCE_DIR must contain the two named Gaussian .mat files.
%   An optional SEED defaults to 20261130. The caller's RNG state is restored.
%
%   Based on Santiago Coelho's
%   code_2025_03_27_generating_SMI_priors.m, Gaussian / Gaussian_wFW branches.
%   Columns: [f, Da, Depar, Deperp, fw, T2a, T2e, p2, p4].
%   Uses base MATLAB only; does not depend on SMI or a statistics toolbox.
%
%   To reproduce the corrected distributed samples, pass the original files
%   from DESIGNER-v2 commit bd0268fc48e79472187cd171df2c502a53777943 as SOURCE_DIR.
%   The numerical arrays are reproducible. MAT headers include the save time.

if nargin < 1 || isempty(output_dir)
    output_dir = fullfile(fileparts(mfilename('fullpath')),'generated_priors');
end
if nargin < 2
    source_dir = [];
end
if nargin < 3
    seed = 20261130;
end
validateattributes(seed,{'numeric'},{'scalar','integer','nonnegative','<=',2^32-1});
previous_rng = rng;
cleanup_rng = onCleanup(@() rng(previous_rng));
rng(seed,'twister');

n_training = 100000;
bounds = [0 1 1 0 0 50 50 0; 1 3 3 1 1 150 120 1];
means = [0.5 2 2 0.7 0.05 90 60 0.45];
sigma = [0.25 1 1 0.3 0.05 10 10 0.25];
names = {'SMI_Gaussian_noFWPrior.mat','SMI_Gaussian_wFWPrior.mat'};
if ~isfolder(output_dir)
    mkdir(output_dir);
end

report.seed = seed;
report.rng = 'twister';
report.columns = {'f','Da','Depar','Deperp','fw','T2a','T2e','p2','p4'};
report.gaussian_means_wFW = means;
report.gaussian_standard_deviations_wFW = sigma;
report.bounds = bounds;
report.fraction_constraint = 'f >= 0, fw >= 0, 1-f-fw >= 0';
report.p4_rule = 'p4 = Uniform(0,1) * 0.9 * p2';
report.mode = 'generate';
if ~isempty(source_dir)
    report.mode = 'condition_existing';
end

for fw = 0:1
    mu = means;
    sd = sigma;
    if ~fw
        mu(5) = 0;
        sd(5) = 0;
    end
    if isempty(source_dir)
        prior = zeros(n_training,9);
        for col = 1:8
            prior(:,col) = truncated_gaussian(n_training,mu(col),sd(col),bounds(:,col));
        end
        prior(:,9) = rand(n_training,1).*prior(:,8)*0.9;
    else
        saved = load(fullfile(source_dir,names{fw+1}),'prior');
        if ~isfield(saved,'prior')
            error('SMI:PriorFormat','The source file must contain a variable named prior.');
        end
        prior = saved.prior;
        validate_prior(prior,n_training,bounds,logical(fw),false);
    end

    % Redraw BOTH fractions jointly. Holding f fixed while redrawing only fw
    % would define a different conditional distribution. Clipping would put
    % an artificial point mass on the f+fw=1 boundary.
    pending = find(1-prior(:,1)-prior(:,5) < 0);
    n_redrawn = numel(pending);
    while ~isempty(pending)
        n = numel(pending);
        f = truncated_gaussian(n,mu(1),sd(1),bounds(:,1));
        f_fw = truncated_gaussian(n,mu(5),sd(5),bounds(:,5));
        keep = 1-f-f_fw >= 0;
        prior(pending(keep),[1 5]) = [f(keep),f_fw(keep)];
        pending = pending(~keep);
    end
    validate_prior(prior,n_training,bounds,logical(fw),true);
    target = fullfile(output_dir,names{fw+1});
    if ~isempty(source_dir) && ~fw
        % Preserve the original noFW file byte-for-byte.
        source = fullfile(source_dir,names{fw+1});
        if ~strcmp(source,target)
            copyfile(source,target);
        end
    else
        save(target,'prior','-v7');
    end
    report.files(fw+1).name = names{fw+1};
    report.files(fw+1).rows = size(prior,1);
    report.files(fw+1).redrawn_fraction_pairs = n_redrawn;
    report.files(fw+1).minimum_extra_axonal_fraction = min(1-prior(:,1)-prior(:,5));
    report.files(fw+1).sample_mean = mean(prior,1);
    report.files(fw+1).sample_standard_deviation = std(prior,1,1);
    fprintf('%s: %d samples, %d fraction pairs redrawn, min EAS fraction %.9g\n', ...
        names{fw+1},size(prior,1),n_redrawn,min(1-prior(:,1)-prior(:,5)));
end
fid = fopen(fullfile(output_dir,'generation_report.json'),'w');
if fid < 0
    error('SMI:ReportWrite','Could not open generation_report.json for writing.');
end
cleanup_file = onCleanup(@() fclose(fid));
fprintf(fid,'%s\n',jsonencode(report,'PrettyPrint',true));
end

function values = truncated_gaussian(n,mu,sd,bounds)
% Repeated batches ensure exactly n samples even with substantial truncation.
if sd == 0
    values = repmat(mu,n,1);
    return
end
values = zeros(n,1);
filled = 0;
while filled < n
    candidates = randn(3*(n-filled),1)*sd+mu;
    candidates = candidates(candidates >= bounds(1) & candidates <= bounds(2));
    take = min(numel(candidates),n-filled);
    values(filled+(1:take)) = candidates(1:take);
    filled = filled+take;
end
end

function validate_prior(prior,n,bounds,include_fw,check_joint)
if ~isa(prior,'double') || ~isreal(prior) || ~isequal(size(prior),[n 9]) || ...
        any(~isfinite(prior(:)))
    error('SMI:PriorFormat','Expected a finite real double 100000-by-9 prior array.');
end
if any(any(prior(:,1:8) < bounds(1,:) | prior(:,1:8) > bounds(2,:))) || ...
        any(prior(:,9) < 0 | prior(:,9) > 0.9*prior(:,8))
    error('SMI:PriorBounds','Samples must respect the Gaussian bounds and p4 <= 0.9*p2.');
end
if ~include_fw && any(prior(:,5) ~= 0)
    error('SMI:PriorCompartments','The noFW prior must have fw = 0.');
end
if check_joint && any(1-prior(:,1)-prior(:,5) < 0)
    error('SMI:PriorFractions','Extra-axonal fractions must be nonnegative.');
end
end
