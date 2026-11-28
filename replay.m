% Regenerate the 480 plotted coefficient-sparsity values of Figure 10c and 10d of Donnarumma et al.,
% "A framework to identify structured behavioral patterns within rodent spatial trajectories",
% Scientific Reports 11, 468 (2021), https://doi.org/10.1038/s41598-020-79744-7, from MATLAB's default stream.
% Runs in MATLAB and in GNU Octave.
%
%   rng(0); z = randn(4071, 1);
%   panel d, day k:  y = A(k) + B(k) * z(3742:3771)      (draws 3741-3770 counting from 0)
%   panel c, day k:  y = A(k) + B(k) * z(4042:4071)      (draws 4041-4070 counting from 0)
%
% The dots are read from the article PDF by extract_figure_points.py (CSV next to this script); a dot
% position has no printed digits, so the comparison uses TOL = 1e-5 axis units (see replay.py).
% MATLAB: rng(0) is rng('default') and randn is MATLAB's own.  Octave's randn is a different algorithm, so
% there the same Mersenne Twister state (mt19937_seed5489_state.txt: 624 words, then a position line) is
% loaded into zig_randn_from_state.m, which rebuilds MATLAB's ziggurat transform.

TOL = 1e-5;
A = [0.276923 0.284251 0.289626 0.382739 0.284466 0.283360 0.271742 0.330120];
B = [0.009454 0.009365 0.009448 0.008772 0.009451 0.009379 0.009371 0.009479];
nz = 4071;
if exist('OCTAVE_VERSION', 'builtin')
  z = zig_randn_from_state(nz, 'mt19937_seed5489_state.txt');
else
  rng('default');
  z = randn(nz, 1);
end
printf('first draws: %.4f %.4f %.4f %.4f  (MATLAB: 0.5377 1.8339 -2.2588 0.8622)\n', z(1:4));

fid = fopen('Scientific-Reports-2021-PMC7801653-10.1038--s41598-020-79744-7-rodent-sparsity-dots.csv', 'r');
C = textscan(fid, '%s %s %f %f %f %f %f %f %f', 'Delimiter', ',', 'HeaderLines', 1);
fclose(fid);
panel = C{2}; day = C{3}; dot = C{4}; yval = C{9};

ok = 0; worst = 0; n = numel(day);
for i = 1:n
  if strcmp(panel{i}, 'c'), first = 4041; else, first = 3741; end
  gen = A(day(i)) + B(day(i)) * z(first + dot(i));      % z is 1-based: draw (first + dot - 1) counting from 0
  d = abs(yval(i) - gen);
  ok = ok + (d <= TOL);
  worst = max(worst, d);
end
printf('largest |published - generated| = %.2e axis units\n', worst);
printf('\n%d of %d plotted coefficient-sparsity values (Figure 10c and 10d) within %g of A + B * z from MATLAB rng(0); randn\n', ok, n, TOL);

if ok ~= n, exit(1); end
