function make_graphical_abstract(root)
%MAKE_GRAPHICAL_ABSTRACT  Compile the single-panel graphical abstract.
%   Source: code/graphical_abstract/graphical_abstract.tex (TikZ); all numbers are
%   read from results/numbers.tex, so make_macros must run first.
%   Output: paper/graphical_abstract.pdf and paper/graphical_abstract.png (300 dpi).
%   Needs pdflatex on the system path; pdftoppm for the PNG.
if nargin < 1, root = fileparts(fileparts(mfilename('fullpath'))); end
src  = fullfile(root, 'code', 'graphical_abstract', 'graphical_abstract.tex');
mac  = fullfile(root, 'results', 'numbers.tex');
bdir = fullfile(tempdir, 'e3w_ga_build');
if ~exist(bdir, 'dir'), mkdir(bdir); end
copyfile(src, fullfile(bdir, 'graphical_abstract.tex'));
copyfile(mac, fullfile(bdir, 'numbers.tex'));
old = cd(bdir); c = onCleanup(@() cd(old));
[st, out] = system('pdflatex -interaction=nonstopmode -halt-on-error graphical_abstract.tex');
if st ~= 0 || ~exist(fullfile(bdir, 'graphical_abstract.pdf'), 'file')
    warning('make_graphical_abstract:latex', 'pdflatex failed; graphical abstract not rebuilt.\n%s', ...
        out(max(1, end-1500):end));
    return
end
copyfile(fullfile(bdir, 'graphical_abstract.pdf'), fullfile(root, 'paper', 'graphical_abstract.pdf'));
[st2, ~] = system(sprintf('pdftoppm -r 300 -png -singlefile graphical_abstract.pdf "%s"', ...
    fullfile(root, 'paper', 'graphical_abstract')));
if st2 ~= 0
    warning('make_graphical_abstract:png', 'pdftoppm not available; PNG not written.');
end
fprintf('Graphical abstract written to paper/graphical_abstract.pdf/.png\n');
end
