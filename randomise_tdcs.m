function T = randomise_tdcs(nMales, nFemales, seed, saveToFile)
%RANDOMISE_TDCS Stratified block randomisation for a 2x2 crossover tDCS study.
%
%   T = RANDOMISE_TDCS(nMales, nFemales)
%   T = RANDOMISE_TDCS(nMales, nFemales, seed)
%   T = RANDOMISE_TDCS(nMales, nFemales, seed, saveToFile)
%
%   Counterbalances two crossover factors within each sex stratum (Male, Female):
%     1. Session order   : 'Real-Sham' vs. 'Sham-Real'
%     2. Direction order : 'R-L then L-R' vs. 'L-R then R-L'
%
%   INPUTS
%     nMales     - Non-negative integer: number of male participants.
%     nFemales   - Non-negative integer: number of female participants.
%     seed       - (Optional) Non-negative integer RNG seed for reproducibility
%                  using the Mersenne Twister ('twister') generator. If omitted
%                  or empty, a random seed in [1, 999999] is generated and printed.
%     saveToFile - (Optional) Logical scalar (default: true). When true, saves
%                  the assignment table to 'randomisation_seed_<seed>.xlsx' in
%                  the current working directory.
%
%   OUTPUT
%     T          - MATLAB table with columns:
%                  Participant, Sex, Session_Order, Direction_Order.

% -------------------------------------------------------------------------
% 1. Input validation and defaults
% -------------------------------------------------------------------------
validateattributes(nMales,   {'numeric'}, {'scalar', 'integer', 'nonnegative'}, mfilename, 'nMales');
validateattributes(nFemales, {'numeric'}, {'scalar', 'integer', 'nonnegative'}, mfilename, 'nFemales');

if nargin < 3 || isempty(seed)
    rng('shuffle');
    seed = randi(999999); % Generate and report a fresh seed
else
    validateattributes(seed, {'numeric'}, {'scalar', 'integer', 'nonnegative'}, mfilename, 'seed');
end

if nargin < 4 || isempty(saveToFile)
    saveToFile = true;
else
    validateattributes(saveToFile, {'logical'}, {'scalar'}, mfilename, 'saveToFile');
end

% Fix random number generator for reproducible allocation
rng(seed, 'twister');

% -------------------------------------------------------------------------
% 2. Define the 2 x 2 factorial cells (Session Order x Direction Order)
% -------------------------------------------------------------------------
%   Cell 1: Real-Sham  | R-L then L-R
%   Cell 2: Real-Sham  | L-R then R-L
%   Cell 3: Sham-Real  | R-L then L-R
%   Cell 4: Sham-Real  | L-R then R-L
sessionLabels   = {'Real-Sham', 'Sham-Real'};
directionLabels = {'R-L then L-R', 'L-R then R-L'};
cellToSession   = [1, 1, 2, 2];
cellToDirection = [1, 2, 1, 2];

% -------------------------------------------------------------------------
% 3. Allocate balanced cell counts and permute within each sex stratum
% -------------------------------------------------------------------------
% Keep RNG call order unchanged: males counts -> females counts -> males perm -> females perm
countsMale   = allocateBalancedCounts(nMales);
countsFemale = allocateBalancedCounts(nFemales);

cellsMale   = repelem(1:4, countsMale);
cellsMale   = cellsMale(randperm(nMales));

cellsFemale = repelem(1:4, countsFemale);
cellsFemale = cellsFemale(randperm(nFemales));

% -------------------------------------------------------------------------
% 4. Build participant assignment table
% -------------------------------------------------------------------------
idsMale   = arrayfun(@(i) sprintf('M%02d', i), (1:nMales)',   'UniformOutput', false);
idsFemale = arrayfun(@(i) sprintf('F%02d', i), (1:nFemales)', 'UniformOutput', false);

allCells       = [cellsMale(:); cellsFemale(:)];
Participant    = [idsMale; idsFemale];
Sex            = [repmat({'M'}, nMales, 1); repmat({'F'}, nFemales, 1)];
SessionOrder   = sessionLabels(cellToSession(allCells))';
DirectionOrder = directionLabels(cellToDirection(allCells))';

T = table(Participant, Sex, SessionOrder, DirectionOrder, ...
    'VariableNames', {'Participant', 'Sex', 'Session_Order', 'Direction_Order'});

% -------------------------------------------------------------------------
% 5. Print summary and balance table
% -------------------------------------------------------------------------
fprintf('\nRandomisation seed: %d  (generator: twister, MATLAB %s)\n', seed, version);
fprintf('Participants: %d Males, %d Females (Total: %d)\n\n', nMales, nFemales, nMales + nFemales);
disp(T);

fprintf('Balance check (counts per cell):\n');
fprintf('%-12s %-14s %6s %6s %6s\n', 'Session', 'Direction', 'M', 'F', 'Total');
for c = 1:4
    fprintf('%-12s %-14s %6d %6d %6d\n', ...
        sessionLabels{cellToSession(c)}, ...
        directionLabels{cellToDirection(c)}, ...
        countsMale(c), countsFemale(c), countsMale(c) + countsFemale(c));
end
fprintf('\n');

% -------------------------------------------------------------------------
% 6. Optional export to Excel
% -------------------------------------------------------------------------
if saveToFile
    outFile = sprintf('randomisation_seed_%d.xlsx', seed);
    writetable(T, outFile);
    fprintf('Saved to %s\n', fullfile(pwd, outFile));
end
end

% =========================================================================
% Local helper function
% =========================================================================
function counts = allocateBalancedCounts(n)
%ALLOCATEBALANCEDCOUNTS Distribute n participants evenly across 4 cells.
%   Full blocks of 4 are distributed equally. A remainder of 2 or 3 adds 1
%   to a randomly chosen complementary pair ({1, 4} or {2, 3}) so both
%   factors stay balanced; any final leftover participant is assigned to a
%   random cell.

counts = floor(n / 4) * ones(1, 4);
remainder = mod(n, 4);

if remainder >= 2
    complementaryPairs = {[1, 4], [2, 3]}; % Opposite session AND direction
    chosenPair = complementaryPairs{randi(2)};
    counts(chosenPair) = counts(chosenPair) + 1;
    remainder = remainder - 2;
end

if remainder == 1
    randomCell = randi(4);
    counts(randomCell) = counts(randomCell) + 1;
end
end
