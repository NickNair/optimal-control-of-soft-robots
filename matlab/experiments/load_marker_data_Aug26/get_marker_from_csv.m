

utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','utils');
if ~exist(utils_dir,'dir')
    utils_dir = fullfile(fileparts(mfilename('fullpath')),'..','..','utils');
end
addpath(utils_dir);
add_repo_paths;

timestamps = 1:5:20;

for i=1:length(timestamps)
[g_ini, m1, m2, m3, m4, t, X] = animate_markers_and_T(data_path(fullfile('load_marker_data_Aug26','markers_and_T_3.csv')), 2, [timestamps(i)]);
end

function [Tsel, m1, m2, m3, m4, t, X] = animate_markers_and_T(csvPath, mode, sel)
% animate_markers_and_T(csvPath, mode, sel)
% mode 1 = animate   (sel = step, default 1)
% mode 2 = snapshots (sel = [times or indices], default [1 mid N])
%
% CSV header expected:
%   stamp, m1_x, m1_y, m1_z, m2_x, ... m4_z, T00..T33

if nargin < 2, error('Usage: animate_markers_and_T(csvPath, mode[, sel])'); end
if nargin < 3, sel = []; end

% defaults for outputs
Tsel = []; m1 = []; m2 = []; m3 = []; m4 = [];

% ---------- load CSV ----------
TBL  = readtable(csvPath);
vars = TBL.Properties.VariableNames;
N    = height(TBL);
if N < 1, error('CSV has no rows.'); end

% time
if any(strcmpi(vars,'stamp')), t = TBL.stamp; else, t = (0:N-1).'; end
t = t - t(1);
X = [ TBL.q0 TBL.q1 TBL.q2 TBL.q3 ];
% markers m1..m4
M = cell(1,4);
for k = 1:4
    vx = sprintf('m%d_x',k); vy = sprintf('m%d_y',k); vz = sprintf('m%d_z',k);
    if all(ismember({vx,vy,vz}, vars))
        M{k} = [TBL.(vx), TBL.(vy), TBL.(vz)];
    else
        M{k} = [];
    end
end


% T 4x4 per row
need = arrayfun(@(r,c) sprintf('T%d%d',r,c), repelem(0:3,4), repmat(0:3,1,4), 'uni', 0);
if ~all(ismember(need, vars)), error('CSV missing some T entries (T00..T33).'); end
T = zeros(4,4,N);
for r = 0:3, for c = 0:3
    T(r+1,c+1,:) = reshape(TBL.(sprintf('T%d%d',r,c)),1,1,[]);
end, end
origin = squeeze(T(1:3,4,:)).'; % Nx3

% ---------- figure & axes ----------
figure('Color','w','Name','Markers & T');
ax = axes; hold(ax,'on'); grid(ax,'on'); view(3);
xlabel('X'); ylabel('Y'); zlabel('Z');

% bounds from data
allPts = origin;
for k = 1:4, if ~isempty(M{k}), allPts = [allPts; M{k}]; end, end %#ok<AGROW>
if isempty(allPts), allPts = [0 0 0]; end
mins = min(allPts,[],1); maxs = max(allPts,[],1);
ctr  = 0.5*(mins+maxs); span = max(maxs-mins);
if span <= 0, span = 1; end
Rbox = span * 0.6;
xlim(ax, [ctr(1)-Rbox, ctr(1)+Rbox]); ylim(ax, [ctr(2)-Rbox, ctr(2)+Rbox]);
zlim(ax, [ctr(3)-Rbox, ctr(3)+Rbox]); axis(ax,'equal');
triadScale = max(0.05, 0.12*span);

if mode == 1
    % ===== MODE 1: ANIMATE =====
    step = 100;
    if ~isempty(sel) && isscalar(sel), step = max(1, round(sel)); end
    title(ax, sprintf('Markers & frame (t = %.3f s)', t(1)));

    % handles
    mkDot  = gobjects(1,4); mkLine = gobjects(1,4); C = lines(4);
    for k = 1:4
        if ~isempty(M{k})
            mkLine(k) = plot3(NaN,NaN,NaN,'-','Color',C(k,:),'LineWidth',1.2);
            mkDot(k)  = scatter3(NaN,NaN,NaN,30,C(k,:),'filled');
        end
    end
    origLine = plot3(NaN,NaN,NaN,'k--','LineWidth',1.0);
    origDot  = scatter3(NaN,NaN,NaN,36,'k','filled');
    hx = plot3(NaN,NaN,NaN,'r-','LineWidth',2);
    hy = plot3(NaN,NaN,NaN,'g-','LineWidth',2);
    hz = plot3(NaN,NaN,NaN,'b-','LineWidth',2);
    tx = text(NaN,NaN,NaN,'X','Color','r','FontWeight','bold');
    ty = text(NaN,NaN,NaN,'Y','Color','g','FontWeight','bold');
    tz = text(NaN,NaN,NaN,'Z','Color','b','FontWeight','bold');

    trailN = 200; % fixed, simple
    for i = 1:step:N
        i0 = max(1, i - trailN);
        % markers
        for k = 1:4
            if ~isempty(M{k})
                set(mkLine(k),'XData',M{k}(i0:i,1),'YData',M{k}(i0:i,2),'ZData',M{k}(i0:i,3));
                set(mkDot(k), 'XData',M{k}(i,1),  'YData',M{k}(i,2),  'ZData',M{k}(i,3));
            end
        end
        % origin trail + dot
        set(origLine,'XData',origin(1:i,1),'YData',origin(1:i,2),'ZData',origin(1:i,3));
        set(origDot, 'XData',origin(i,1),   'YData',origin(i,2),   'ZData',origin(i,3));
        % triad

        Rc = T(1:3,1:3,i); oc = origin(i,:).';
        Px = oc + triadScale * Rc(:,1);
        Py = oc + triadScale * Rc(:,2);
        Pz = oc + triadScale * Rc(:,3);
        set(hx,'XData',[oc(1) Px(1)],'YData',[oc(2) Px(2)],'ZData',[oc(3) Px(3)]);
        set(hy,'XData',[oc(1) Py(1)],'YData',[oc(2) Py(2)],'ZData',[oc(3) Py(3)]);
        set(hz,'XData',[oc(1) Pz(1)],'YData',[oc(2) Pz(2)],'ZData',[oc(3) Pz(3)]);
        set(tx,'Position',Px.'); set(ty,'Position',Py.'); set(tz,'Position',Pz.');
        title(ax, sprintf('Markers & frame (t = %.3f s)', t(i)));
        
        drawnow limitrate
        pause(0.01); % tiny delay so you can see it move
    end

else
    % ===== MODE 2: SNAPSHOTS =====
    if isempty(sel)
        idxSel = unique([1, round(N/2), N]);
    else
        sel = sel(:).';
        if all(sel==round(sel)) && all(sel>=1 & sel<=N)
            idxSel = arrayfun(@(ts) nearestIndex(t,ts), sel); % times -> nearest rows
            idxSel = unique(idxSel,'stable');
        end
    end

    title(ax, sprintf('Snapshots at t = %s s', ...
        strjoin(arrayfun(@(i)sprintf('%.3f',t(i)), idxSel, 'uni', 0), ', ')));
    
    % show full origin path for context
    plot3(origin(:,1), origin(:,2), origin(:,3), 'k--', 'LineWidth', 1.0);

    C = lines(max(3,numel(idxSel))); shapes = {'o','o','o','o'};
    for j = 1:numel(idxSel)
        i = idxSel(j); col = C(j,:);
        % markers at this time
        for k = 1:4
            if ~isempty(M{k})
                scatter3(M{k}(i,1), M{k}(i,2), M{k}(i,3), 64, col, 'filled', ...
                         'Marker', shapes{1+mod(k-1,numel(shapes))});
            end
        end
        % triad at this time        
        Rc = T(1:3,1:3,i); oc = origin(i,:).';
        Px = oc + triadScale * Rc(:,1);
        Py = oc + triadScale * Rc(:,2);
        Pz = oc + triadScale * Rc(:,3);
        plot3([oc(1) Px(1)], [oc(2) Px(2)], [oc(3) Px(3)], 'r-', 'LineWidth', 2);
        plot3([oc(1) Py(1)], [oc(2) Py(2)], [oc(3) Py(3)], 'g-', 'LineWidth', 2);
        plot3([oc(1) Pz(1)], [oc(2) Pz(2)], [oc(3) Pz(3)], 'b-', 'LineWidth', 2);
        text(Px(1),Px(2),Px(3),sprintf('X (%.3fs)',t(i)),'Color','r','FontSize',9,'FontWeight','bold');
        text(Py(1),Py(2),Py(3),sprintf('Y (%.3fs)',t(i)),'Color','g','FontSize',9,'FontWeight','bold');
        text(Pz(1),Pz(2),Pz(3),sprintf('Z (%.3fs)',t(i)),'Color','b','FontSize',9,'FontWeight','bold');
        scatter3(oc(1),oc(2),oc(3), 50, col, 'filled'); % origin dot
    end

    % ---- outputs if exactly one selection ----
    if nargout > 0 && numel(idxSel) == 1
        ii   = idxSel(1);
        Tsel = T(:,:,ii);
        if ~isempty(M{1}), m1 = M{1}(ii,:).'; end
        if ~isempty(M{2}), m2 = M{2}(ii,:).'; end
        if ~isempty(M{3}), m3 = M{3}(ii,:).'; end
        if ~isempty(M{4}), m4 = M{4}(ii,:).'; end
    end
end
end

% ---- helper ----
function i = nearestIndex(t, ts)
[~, i] = min(abs(t - ts));
end
