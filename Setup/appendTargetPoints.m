function target = appendTargetPoints(target, file)
%APPENDTARGETPOINTS  Grid points plus points on likely flights.
%
%   target = appendTargetPoints(target, file)   target: N x 3 grid [m]
%
%   The grid stands for an unknown trajectory: every part of the volume counts
%   the same. The appended points say where the drone is most likely to be, as
%   Aissaoui et al. (2018) do with expected marker positions. Both costs are
%   means over the points, so the number appended sets the weight:
%       share = appended / (grid + appended)
%   The file (made by makeTrajectoryCloud, in Setup/) holds points (M x 3, in
%   random order), share and note. Share belongs to the file, and the file to the
%   preset name, so that a normalisation table or seed archive cannot be reused
%   with another set of points.
    f = fullfile(fileparts(mfilename('fullpath')), file);
    if ~isfile(f)
        error('appendTargetPoints:NoFile', 'No point cloud %s. Make it with makeTrajectoryCloud.', f);
    end
    S = load(f, 'points', 'share');
    n = round(size(target, 1) * S.share / (1 - S.share));
    if n > size(S.points, 1)
        error('appendTargetPoints:TooFew', 'A share of %.2f needs %d points, %s holds %d.', S.share, n, file, size(S.points, 1));
    end
    target = [target; S.points(1:n, :)];
end
