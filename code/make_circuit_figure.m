function make_circuit_figure(root)
%MAKE_CIRCUIT_FIGURE  Compile the circuit diagram of the charging-garage model.
%   Source: code/circuit/fig11_circuit.tex (circuitikz). The drawing uses the
%   parameters of code/simulink/pq_config.m and the topology built by
%   code/simulink/build_charger_cluster.m; the transformer rating is read from
%   paper/numbers.tex (\StrRef), so make_macros must run first.
%   Output: figures/fig11_circuit.pdf (vector) and figures/fig11_circuit.png (300 dpi).
%   Needs pdflatex (with circuitikz) on the system path; pdftoppm for the PNG.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
src  = fullfile(root, 'code', 'circuit', 'fig11_circuit.tex');
mac  = fullfile(root, 'results', 'numbers.tex');
bdir = fullfile(tempdir, 'e3w_circuit_build');
if ~exist(bdir, 'dir'), mkdir(bdir); end
copyfile(src, fullfile(bdir, 'fig11_circuit.tex'));
copyfile(mac, fullfile(bdir, 'numbers.tex'));
old = cd(bdir); c = onCleanup(@() cd(old));
[st, out] = system('pdflatex -interaction=nonstopmode -halt-on-error fig11_circuit.tex');
if st ~= 0 || ~exist(fullfile(bdir, 'fig11_circuit.pdf'), 'file')
    warning('make_circuit_figure:latex', ...
        'pdflatex failed; circuit figure not rebuilt (existing file kept).\n%s', ...
        out(max(1, end-1500):end));
    return
end
copyfile(fullfile(bdir, 'fig11_circuit.pdf'), fullfile(root, 'figures', 'fig11_circuit.pdf'));
[st2, ~] = system(sprintf('pdftoppm -r 300 -png -singlefile fig11_circuit.pdf "%s"', ...
    fullfile(root, 'figures', 'fig11_circuit')));
if st2 ~= 0
    warning('make_circuit_figure:png', 'pdftoppm not available; PNG not written.');
end
fprintf('Circuit diagram written to figures/fig11_circuit.pdf\n');
end
