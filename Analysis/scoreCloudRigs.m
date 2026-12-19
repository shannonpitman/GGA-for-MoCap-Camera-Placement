function T = scoreCloudRigs(preset, runFiles, opts)
%SCORECLOUDRIGS  The four rendered rigs and any GA runs on one _traj preset's CF3 cost.
%
%   T = scoreCloudRigs('openmv_cab_2p5m_fp_any_traj_cloud')
%   T = scoreCloudRigs(preset, ["<run>.mat", ...])     also each run's best solution
%   T = scoreCloudRigs(..., NormFrom = '<preset>')      borrow another preset's CF3
%       table (before this preset has its own: indicative only)
%
%   Per rig: J and its two terms on the preset's own normalisation table; grid
%   points seen by fewer than two cameras (within range); and flightJ, the same
%   cost on the flight points alone (the grid's coverage penalties left out),
%   with the flight-point resolution [mm] and occlusion [deg] behind it.
%
%   For a _cloud preset a rig that covers the whole grid has J == flightJ. The
%   2 m hexagon leaves 20 grid points to one camera, so its J carries their
%   penalty; its flightJ is the bar: a GA rig is worth rendering only if it
%   leaves no grid point uncovered and its J is below the hexagon's flightJ.
%   The rigs are knownRigs2p5m (as rendered); a run's best solution is scored as
%   the GA left it.
    arguments
        preset (1,:) char
        runFiles string = strings(0)
        opts.NormFrom (1,:) char = ''
    end
    addProjectPaths();
    cfg = runConfig(preset);
    s = buildRunSpecs(cfg, cfg.CameraRange(1), 3, cfg.TargetTypes(1), cfg.GridModes(1), cfg.Spacings(1));
    if ~isempty(opts.NormFrom)
        b = runConfig(opts.NormFrom);
        n = buildRunSpecs(b, b.CameraRange(1), 3, b.TargetTypes(1), b.GridModes(1), b.Spacings(1));
        for f = ["uncertNorm" "occlNorm" "uncertUtopia" "occlUtopia"], s.PreComputed.(f) = n.PreComputed.(f); end
        s.PreComputed.normSource = ['borrowed from ' opts.NormFrom];
    end
    if ~strcmp(s.PreComputed.normSource, 'normTable') && isempty(opts.NormFrom)
        warning('scoreCloudRigs:NoTable', ['%s has no normalisation table yet: J is on the default ' ...
            'constants. Run its CF1/CF2 phase and buildNormFromBatch first (runFullRerun does both).'], preset);
    end
    nG = s.NumGridPoints;  isG = (1:s.NumPoints).' <= nG;
    if nG == s.NumPoints, error('scoreCloudRigs:NoFlightPoints', '%s has no flight points (use a _traj preset).', preset); end

    R = knownRigs2p5m();  names = [R.name];  chrom = vertcat(R.chromosome);
    for f = runFiles(:).'
        q = load(f, 'saveData');  [~, nm] = fileparts(f);
        names(end+1) = string(nm);  chrom(end+1, :) = q.saveData.BestSolution.Chromosome(:).'; %#ok<AGROW>
    end

    T = table();
    for k = 1:numel(names)
        [cm, cc] = setupCameras(chrom(k, :), s.Cams, s.Resolution, s.Focal, s.FocalWide, s.PrincipalPoint, s.PixelSize);
        [u, uu] = resUncertainty(s, cm, cc);  [o, oo] = dynamicOcclusion(s, cm, cc);  [J, Ju, Jo] = cf3Terms(u, o, s);
        vis = projectVisibilityOcclusion(cm, s.Target, cc, s.Resolution, s.PreComputed.maxCameraRange, ...
            s.PreComputed.maxCameraRangeWide, s.FocalWide);
        unc = nnz(isG & sum(vis, 2) < 2);
        uf = mean(uu(~isG));  of = mean(oo(~isG));  Jf = cf3Terms(uf, of, s);
        T = [T; table(names(k), J, Ju, Jo, unc, Jf, 1e3*uf, of, ...
            'VariableNames', {'rig', 'J', 'Junc', 'Jocc', 'gridUnder2Cams', 'flightJ', 'flightResMm', 'flightOccDeg'})]; %#ok<AGROW>
    end
    fprintf('\n%s (%d grid + %d flight points; table: %s)\n', preset, nG, s.NumPoints - nG, s.PreComputed.normSource);
    disp(T);
    fprintf('Bar: the 2 m hexagon''s flightJ = %.4f. A GA rig qualifies with gridUnder2Cams = 0 and J below it.\n', ...
        T.flightJ(T.rig == "2 m hexagon"));
end
