function tests = test_generate_smi_priors
tests = functiontests(localfunctions);
end

function setupOnce(testCase)
root = fileparts(fileparts(mfilename('fullpath')));
testCase.TestData.root = root;
testCase.TestData.oldPath = path;
addpath(fullfile(root,'scripts'));
testCase.TestData.work = tempname;
mkdir(testCase.TestData.work);
end

function teardownOnce(testCase)
path(testCase.TestData.oldPath);
rmdir(testCase.TestData.work,'s');
end

function testGenerationIsPhysicalAndReproducible(testCase)
first = fullfile(testCase.TestData.work,'fresh1');
second = fullfile(testCase.TestData.work,'fresh2');
state = rng;
generate_smi_priors(first,[],20261130);
verifyEqual(testCase,rng,state);
generate_smi_priors(second,[],20261130);
for name = {'SMI_Gaussian_noFWPrior.mat','SMI_Gaussian_wFWPrior.mat'}
    a = load(fullfile(first,name{1}),'prior');
    b = load(fullfile(second,name{1}),'prior');
    verifySize(testCase,a.prior,[100000 9]);
    verifyEqual(testCase,a.prior,b.prior);
    verifyGreaterThanOrEqual(testCase,1-a.prior(:,1)-a.prior(:,5),0);
    verifyLessThanOrEqual(testCase,a.prior(:,9),0.9*a.prior(:,8));
end
end

function testConditioningChangesOnlyInvalidPairs(testCase)
source = fullfile(testCase.TestData.work,'source');
mkdir(source);
names = {'SMI_Gaussian_noFWPrior.mat','SMI_Gaussian_wFWPrior.mat'};
for name = names
    copyfile(fullfile(testCase.TestData.root,'src','designer2','data',name{1}),fullfile(source,name{1}));
end
saved = load(fullfile(source,names{2}),'prior');
prior = saved.prior;
prior(1:2,[1 5]) = [0.95 0.1; 0.97 0.2];
save(fullfile(source,names{2}),'prior','-v7');
output = fullfile(testCase.TestData.work,'conditioned');
report = generate_smi_priors(output,source);
verifyEqual(testCase,report.files(2).redrawn_fraction_pairs,2);
updated = load(fullfile(output,names{2}),'prior');
verifyEqual(testCase,updated.prior(3:end,:),prior(3:end,:));
verifyEqual(testCase,updated.prior(:,[2:4 6:9]),prior(:,[2:4 6:9]));
verifyGreaterThan(testCase,1-updated.prior(:,1)-updated.prior(:,5),0);
verifyEqual(testCase,readBytes(fullfile(output,names{1})), ...
    readBytes(fullfile(source,names{1})));
end

function bytes = readBytes(file)
fid = fopen(file,'r');
cleanup = onCleanup(@() fclose(fid));
bytes = fread(fid,Inf,'*uint8');
end
