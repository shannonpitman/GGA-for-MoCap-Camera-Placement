function m = coverageOnlyMask(specs, n)
%COVERAGEONLYMASK  Target points that count only for coverage (n x 1 logical).
%   runConfig GridCoverageOnly (the _cloud presets) marks the grid points of a
%   _traj preset: each adds to both CF3 terms only the penalty for being seen by
%   fewer than two cameras (resolution 1.5 / 0.75 m, occlusion 720 / 360 deg, as
%   for any point), and nothing once two cameras see it. Resolution and occlusion
%   are scored on the other (flight) points, and both costs are divided by their
%   number. All false when the option is off or the specs predate it (2026-12-19).
    m = false(n, 1);
    if isfield(specs, 'CoverageOnly') && any(specs.CoverageOnly)
        assert(numel(specs.CoverageOnly) == n, 'coverageOnlyMask:size', ...
            'specs.CoverageOnly has %d entries for %d target points: rebuild the specs after changing specs.Target.', ...
            numel(specs.CoverageOnly), n);
        m = logical(specs.CoverageOnly(:));
    end
end
