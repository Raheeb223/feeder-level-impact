function export_simulink_figures(root)
%EXPORT_SIMULINK_FIGURES  Export the Simulink/Simscape test circuits as vector figures.
%   The models are built with the same function and parameters as in the study
%   (build_charger_cluster, pq_config), with few chargers so that the diagrams stay
%   legible. For the drawing only, all blocks other than the element shown are
%   deleted from the generated model before printing:
%     sl_top.pdf        network from the 11 kV source to the garage bus
%     sl_chargerA.pdf   inside one charger A (transformer, bridge, DC side, battery)
%     sl_chargerB.pdf   inside one charger B (averaged PFC model and controller)
%   The IEC 61000-3-2 test and the EMF sweep use the same model with one charger.
%   PDFs are cropped with pdfcrop when it is installed.
if nargin < 1, root = fileparts(fileparts(fileparts(mfilename('fullpath')))); end
outDir = fullfile(root, 'figures');
if ~exist(outDir, 'dir'), mkdir(outDir); end
c0 = pq_config([]);
setappdata(0, 'slAutoroute', true);            % route lines for legible diagrams
cleanup = onCleanup(@() rmappdata(0, 'slAutoroute'));

% (1) network from the 11 kV source to the garage bus (no chargers connected)
mdl = build_charger_cluster(0, 'A', c0);
out(mdl, fullfile(outDir, 'sl_top.pdf')); close_system(mdl, 0);

% (2) single charger A and charger B: all other blocks removed
mdl = build_charger_cluster(1, 'A', c0);
isolate(mdl, '^Ch01_'); out(mdl, fullfile(outDir, 'sl_chargerA.pdf')); close_system(mdl, 0);
mdl = build_charger_cluster(1, 'B', c0);
isolate(mdl, '^Ch01_'); out(mdl, fullfile(outDir, 'sl_chargerB.pdf')); close_system(mdl, 0);
end

function isolate(mdl, pattern)
%ISOLATE  Delete every top-level block that does not match pattern (drawing only).
b = find_system(mdl, 'SearchDepth', 1, 'Type', 'Block');
names = get_param(b, 'Name');
del = b(cellfun(@isempty, regexp(names, pattern, 'once')));
for k = 1:numel(del), delete_block(del{k}); end
L = find_system(mdl, 'FindAll', 'on', 'Type', 'line');
for k = 1:numel(L)
    try
        if get_param(L(k), 'SrcBlockHandle') < 0 || any(get_param(L(k), 'DstBlockHandle') < 0)
            delete_line(L(k));
        end
    catch
    end
end
end

function out(sys, f)
print(['-s' sys], '-dpdf', f);
tmp = [tempname '.pdf'];
if system(sprintf('pdfcrop --margins 2 "%s" "%s"', f, tmp)) == 0 && isfile(tmp), movefile(tmp, f, 'f'); end
fprintf('exported %s\n', f);
end
