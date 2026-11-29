function [taufactor,norm] = time_edge_correction_density_cross(t1,t2,tau_edges,timewin)
% TIME_EDGE_CORRECTION_DENSITY_CROSS time edge correction for
% cross-correlation

% Copyright (C) 2021 Thomas Shaw, and Sarah Veatch
% This file is part of SMLM SPACETIME RESOLUTION
% SMLM SPACETIME RESOLUTION is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
% SMLM SPACETIME RESOLUTION is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
% You should have received a copy of the GNU General Public License
% along with SMLM SPACETIME RESOLUTION.  If not, see <https://www.gnu.org/licenses/>

ntout = numel(tau_edges) -1;
% check validity of timewin argument
if ~timewin_isvalid(timewin)
    error('time_edge_correction: invalid time window provided');
end

tau_edges = tau_edges(:).';
ntout = numel(tau_edges) - 1;
dtau = diff(tau_edges);

if ntout < 1 || any(~isfinite(tau_edges)) || any(dtau <= 0)
    error('time_edge_correction: invalid tau bin edges');
end

if any(~isfinite(t1(:))) || any(~isfinite(t2(:)))
    error('time_edge_correction: times must be finite');
end

% Count occurrences of each unique time without repeated full-array scans.
[timevec1, ~, group1] = unique(t1(:));
[timevec2, ~, group2] = unique(t2(:));

%timevec1 = sort(unique(t1));
%timevec2 = sort(unique(t2));
%fprintf('There are %f times as many points as unique times\n', numel(t)/numel(timevec));

Nperframe1 = accumarray(group1, ones(size(group1)), ...
    [numel(timevec1), 1]);
Nperframe2 = accumarray(group2, ones(size(group2)), ...
    [numel(timevec2), 1]);

clear group1 group2

%Nperframe1 = arrayfun(@(tt) sum(t1 == tt), timevec1);
%Nperframe2 = arrayfun(@(tt) sum(t2 == tt), timevec2);


% All vectors above are columns.
% Limit each pairwise block to roughly one million elements.
maxPairElements = 1e6;

block2 = min(numel(timevec2), floor(sqrt(maxPairElements)));
block1 = max(1, floor(maxPairElements / max(1, block2)));

pairCounts = zeros(ntout, 1);

for first1 = 1:block1:numel(timevec1)
    idx1 = first1:min(first1 + block1 - 1, numel(timevec1));

    for first2 = 1:max(1, block2):numel(timevec2)
        idx2 = first2:min(first2 + block2 - 1, numel(timevec2));

        % Rows represent dataset 1; columns represent dataset 2.
        timediffs = timevec2(idx2).' - timevec1(idx1);
        weights = Nperframe1(idx1) * Nperframe2(idx2).';

        [~, ~, bin] = histcounts(timediffs(:), tau_edges);

        weights = weights(:);
        valid = bin > 0;

        if any(valid)
            pairCounts = pairCounts + accumarray( ...
                bin(valid), weights(valid), [ntout, 1], @sum, 0);
        end

        clear timediffs weights bin valid
    end
end

exptauperbin = pairCounts ./ dtau(:);

norm = double(numel(t1)) * double(numel(t2)) / ...
    timewin_duration(timewin);

taufactor = exptauperbin.' / norm;
end

% 
% tmax1 = numel(timevec1);
% tmax2 = numel(timevec2);
% 
% timediffs = timevec2 - timevec1';
% weights = Nperframe2.*Nperframe1';
% 
% dtau = diff(tau_edges);
% 
% [~, ~, bin] = histcounts(timediffs(:), tau_edges);
% inds = bin>0;
% exptauperbin = accumarray(bin(inds), weights(inds)',[ntout,1])./dtau(:);
% 
% norm = numel(t1)*numel(t2) / timewin_duration(timewin);
% taufactor = exptauperbin'/norm;
