function f = makeTrajectoryCloud(name, paths, opts)
%MAKETRAJECTORYCLOUD  Save likely flight points for the '_traj' presets.
%
%   makeTrajectoryCloud("sweep", P)               P: N x 3 positions [m], GA world frame
%   makeTrajectoryCloud("sweep", {P1, P2, ...})   several flights, weighted equally
%   makeTrajectoryCloud(..., share=0.5, n=600, note="...")
%
%   Writes Setup/flight_cloud_<name>.mat, used by <preset>_traj_<name>. Give
%   positions sampled evenly in time, so places where the drone stays longer count
%   more. GA world frame: origin on the floor at the centre of the flight space,
%   z up (Motive [X Y Z] in metres -> [-X Z Y]).
    arguments
        name (1,1) string {mustBeValidVariableName}
        paths
        opts.share (1,1) double {mustBeGreaterThan(opts.share, 0), mustBeLessThan(opts.share, 1)} = 0.5
        opts.n (1,1) double {mustBeInteger, mustBePositive} = 600
        opts.note (1,1) string = ""
    end
    if ~iscell(paths), paths = {paths}; end
    s = RandStream('mt19937ar', 'Seed', 1);  each = ceil(opts.n / numel(paths));  points = [];
    for i = 1:numel(paths)
        P = paths{i};
        assert(size(P, 2) == 3 && all(isfinite(P), 'all'), 'makeTrajectoryCloud:points', 'Flight %d must be N x 3 and finite.', i);
        points = [points; P(round(linspace(1, size(P, 1), min(each, size(P, 1)))), :)]; %#ok<AGROW>
    end
    points = points(randperm(s, size(points, 1)), :);  share = opts.share;  note = opts.note; %#ok<NASGU>
    f = fullfile(fileparts(mfilename('fullpath')), "flight_cloud_" + name + ".mat");
    assert(~isfile(f), 'makeTrajectoryCloud:exists', '%s exists. Use a new name: old runs depend on it.', f);
    save(f, 'points', 'share', 'note');
    fprintf('%d points, share %.2f -> %s\n', size(points, 1), share, f);
end
