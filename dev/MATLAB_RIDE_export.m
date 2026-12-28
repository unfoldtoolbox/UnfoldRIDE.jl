% Run the original MATLAB RIDE on the sample data (samp_face.mat) with the
% configuration of MATLAB_RIDE_single_subject.m and export the results to hdf5,
% so that they can be compared to UnfoldRIDE (dev/compare_with_matlab.jl).
%
% Usage (from the repository root):
%   matlab -batch "run('dev/MATLAB_RIDE_export.m')"
%
% Outputs:
%   dev/data/matlab_results_all.h5   all 65 channels, shared latencies
%   dev/data/matlab_results_ch44.h5  channel 44 only
%
% All arrays keep their MATLAB layout (samples x channels, trials x 1) when read
% with HDF5.jl; latency_c/latency_r are in ms, latency_i in samples.

rng(1); % reproducible random latencies for trials without x-corr peak
repo = fileparts(fileparts(mfilename('fullpath')));
addpath(genpath(fullfile(repo, 'dev', 'RIDE', 'RIDE_call')));
load(fullfile(repo, 'dev', 'RIDE', 'RIDE_call', 'example', 'samp_face.mat')); % data, rt, chanlocs

export_run(data, rt, fullfile(repo, 'dev', 'data', 'matlab_results_all.h5'));
export_run(data(:, 44, :), rt, fullfile(repo, 'dev', 'data', 'matlab_results_ch44.h5'));

function export_run(data, rt, file)
    cfg = [];
    cfg.samp_interval = 2;
    cfg.epoch_twd = [-100, 1000];
    cfg.comp.name = {'s', 'c', 'r'};
    cfg.comp.twd = {[0, 500], [100, 900], [-300, 300]};
    cfg.comp.latency = {0, 'unknown', rt};
    cfg.prg = 0;
    cfg = RIDE_cfg(cfg);
    results = RIDE_call(data, cfg);

    if exist(file, 'file'), delete(file); end
    names = {'erp', 'erp_new', 'residue', 's', 'c', 'r', 's_sl', 'c_sl', 'r_sl'};
    for k = 1:numel(names)
        write_array(file, ['/', names{k}], results.(names{k}));
    end
    write_array(file, '/latency_c', results.latency_c(:));   % ms, relative to the median
    write_array(file, '/latency_r', results.latency_r(:));
    write_array(file, '/rt', rt(:));
    li = results.latency_i{1};                               % samples, one column per outer iteration
    write_array(file, '/latency_i', li);
    write_array(file, '/no_p', results.no_p{1}(:));
    write_array(file, '/corr_i', results.corr_i{1});
    write_array(file, '/samp_interval', cfg.samp_interval);
    write_array(file, '/epoch_twd', cfg.epoch_twd(:));
end

function write_array(file, name, x)
    x = double(x);
    h5create(file, name, size(x));
    h5write(file, name, x);
end
