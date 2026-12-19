function [errorVolume, uncertainties] = resUncertainty(specs, cameras, CamCenters)
% Second output: per-point uncertainty [m], for cost-field plots.
%Computes total uncertainty due to image quantisation over a 3D target
%Space for a given chromosome (camera arrangement) 
    numCams = specs.Cams;

    %Camera Parameters
    resolution = specs.Resolution;
    TargetSpace = specs.Target;

    adjacentSurfaces = specs.PreComputed.adjacentSurfaces;
    du = specs.PreComputed.du;
    dv = specs.PreComputed.dv;
    penaltyUncertainty = specs.PreComputed.penaltyUncertainty;
    w2 = specs.PreComputed.w2;

    numPoints = specs.NumPoints;
    uncertainties = zeros(numPoints,1);

    % Viewing-angle pixel noise (runConfig ViewAngleGain/Norm, _ang presets).
    % Specs saved before 2026-12-19 have neither field: gain 0, the old cost.
    angGain = 0;  angNorm = 1;
    if isfield(specs.PreComputed, 'viewAngleGain'), angGain = specs.PreComputed.viewAngleGain; end
    if isfield(specs.PreComputed, 'viewAngleNorm'), angNorm = specs.PreComputed.viewAngleNorm; end

    % Batched projection of every point through every camera, done once
    % here instead of numPoints*numCams per-point project() calls inside the
    % loop. Visibility is the shared FOV + range test used by the occlusion
    % term and the coverage statistics. Returns U, V, visMask (numPoints x numCams).
    [visMask, ~, U, V] = projectVisibilityOcclusion(cameras, TargetSpace, CamCenters, ...
        resolution, specs.PreComputed.maxCameraRange, specs.PreComputed.maxCameraRangeWide, ...
        specs.FocalWide);

    % Coverage-only points (runConfig GridCoverageOnly, _cloud presets): only the
    % penalty for fewer than two cameras, and the mean is over the other points.
    covOnly = coverageOnlyMask(specs, numPoints);

    parfor p =1:numPoints
        if covOnly(p)
            nv = nnz(visMask(p,:));
            uncertainties(p) = penaltyUncertainty*(nv == 0) + 0.5*penaltyUncertainty*(nv == 1);
        else
            uncertainties(p) = computePointUncertainty(TargetSpace(p,:), cameras, CamCenters, ...
                numCams, adjacentSurfaces, du,dv, penaltyUncertainty, w2, resolution, ...
                U(p,:), V(p,:), visMask(p,:), angGain, angNorm);
        end
    end

    if any(covOnly)
        errorVolume = sum(uncertainties) / nnz(~covOnly);
    else
        errorVolume = mean(uncertainties);
    end
end
