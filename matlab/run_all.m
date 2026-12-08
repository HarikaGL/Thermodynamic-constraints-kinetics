function run_all
%RUN_ALL  Run every MATLAB script of the article in order and record the output, the run time and the hardware.
%   Writes output/matlab/run_all_output.txt (all printed numbers, then a timing table) and the figures in
%   output/matlab/figures/.  Each script runs in its own workspace and its printed output is captured with evalc
%   (so the log is complete also when MATLAB is driven from another program); wall-clock time (tic/toc) and CPU time of the
%   MATLAB process (cputime, summed over all threads) are recorded per script.  Core-hours = total CPU time / 3600.
%   Requires MATLAB R2020a or later (no toolboxes).  Python twin: python/run_all.py
here = fileparts(mfilename('fullpath')); addpath(here);
P = project_setup(); out = fileparts(P.figdir);
logfile = fullfile(out, 'run_all_output.txt');
fid = fopen(logfile, 'w'); cleanup = onCleanup(@() fclose(fid));
say = @(varargin) emit(fid, sprintf(varargin{:}));
say('run_all.m  %s\n', char(datetime('now', 'Format', 'yyyy-MM-dd''T''HH:mm:ss')));
say('platform: %s\n', computer);
say('cpu: %s  (physical cores: %d)\n', cpu_name(), feature('numcores'));
say('%s\n', mem_info());
v = ver('MATLAB'); say('MATLAB %s %s\n', v.Version, v.Release);
main = {'tab_rate_constants', 'tab_detailed_balance', 'fig_triangle', 'tab_pgi_haldane', 'tab_erythrocyte_dG', ...
        'tab_bibi', 'fig_bibi', 'haldane_aco2_data', 'aco2_mechanism', 'fig_aco2'};
si = {'problems', 'tab_loops_rank', 'loop_examples', 'fig_king_altman', 'cycle_flux_check', 'tab_rapid_equilibrium', ...
      'tab_atp_loops_standard', 'tab_substrate_cycle', 'fig_substrate_cycle', 'fig_pgi', 'fig_atp_targets', 'tab_ck', ...
      'fig_ck'};
groups = {'MAIN TEXT', main; 'SUPPORTING INFORMATION', si};
names = {}; wall = []; cpu = []; ok = [];
for g = 1:2
    say('\n######## %s ########\n', groups{g, 1});
    for i = 1:numel(groups{g, 2})
        name = groups{g, 2}{i};
        say('\n==================== %s ====================\n', name);
        c0 = cputime; t0 = tic; status = true;
        try
            txt = evalc('run_one(name)');
        catch err
            txt = ''; status = false;
        end
        emit(fid, txt);
        if ~status, say('*** ERROR: %s ***\n', err.message); end
        names{end+1} = name; wall(end+1) = toc(t0); cpu(end+1) = cputime - c0; ok(end+1) = status; %#ok<AGROW>
        close all force;
    end
end
say('\n######## RUN TIME ########\n');
say('%-24s %9s %9s  status\n', 'script', 'wall (s)', 'CPU (s)');
for i = 1:numel(names)
    st = 'ok'; if ~ok(i), st = 'ERROR'; end
    say('%-24s %9.2f %9.2f  %s\n', names{i}, wall(i), cpu(i), st);
end
say('%-24s %9.2f %9.2f\n', 'total', sum(wall), sum(cpu));
say('wall-clock hours = %.4f; core-hours (CPU time / 3600) = %.4f; scripts with errors: %d\n', ...
    sum(wall)/3600, sum(cpu)/3600, sum(~ok));
fprintf('\nwrote output/matlab/run_all_output.txt\n');
end

function emit(fid, txt)
% Print to the Command Window and append to the log file.
fprintf('%s', txt); fprintf(fid, '%s', txt);
end

function run_one(name)
% Runs a script or a function file in this function's own workspace.
eval(name);
end

function s = cpu_name()
s = '';
try
    if isunix && ~ismac
        [~, s] = system('grep -m1 "model name" /proc/cpuinfo | cut -d: -f2');
    elseif ismac
        [~, s] = system('sysctl -n machdep.cpu.brand_string');
    else
        s = getenv('PROCESSOR_IDENTIFIER');
    end
catch
end
s = strtrim(s);
end

function s = mem_info()
s = 'memory: unknown';
try
    if isunix && ~ismac
        [~, r] = system('grep MemTotal /proc/meminfo'); kb = sscanf(regexprep(r, '[^0-9]', ' '), '%f');
        s = sprintf('memory: %.0f GB', kb(1)/1024^2);
    elseif ismac
        [~, r] = system('sysctl -n hw.memsize'); s = sprintf('memory: %.0f GB', str2double(r)/1024^3);
    end
catch
end
end
