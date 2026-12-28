rng(1);
repo = fullfile(fileparts(mfilename('fullpath')), '..', '..', '..');
addpath(genpath(fullfile(repo,'dev','RIDE','RIDE_call')));
addpath(pwd);
load(fullfile(repo,'dev','RIDE','RIDE_call','example','samp_face.mat'));
for k = 1:2
  if k==1, d = data(:,44,:); f = 'dbg_ch44.h5'; else, d = data; f = 'dbg_all.h5'; end
  if exist(f,'file'), delete(f); end
  cfg = []; cfg.samp_interval = 2; cfg.epoch_twd = [-100,1000];
  cfg.comp.name = {'s','c','r'}; cfg.comp.twd = {[0,500],[100,900],[-300,300]};
  cfg.comp.latency = {0,'unknown',rt}; cfg.prg = 0; cfg = RIDE_cfg(cfg);
  r = RIDE_call_dbg(d,cfg,f);
  h5create(f,'/latency_i',size(r.latency_i{1})); h5write(f,'/latency_i',double(r.latency_i{1}));
  h5create(f,'/latency_c',size(r.latency_c(:))); h5write(f,'/latency_c',double(r.latency_c(:)));
  h5create(f,'/c',size(r.c)); h5write(f,'/c',double(r.c));
end
