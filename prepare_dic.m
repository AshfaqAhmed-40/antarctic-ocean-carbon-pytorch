% Adapted from Ashfaq Ahmed's ABS-Darwin v1 MATLAB validation script.
% Run from project root after setting ABS_OBS, ABS_OUTPUT, ABS_INPUT.
if ~isfolder('private'), mkdir('private'); end
CFG = struct();

% ---------------- paths (all read-only except FIG_DIR) ----------------
CFG.OBS_ROOT=getenv('ABS_OBS');
CFG.MODEL_OUT=getenv('ABS_OUTPUT');
CFG.INPUT_DIR=getenv('ABS_INPUT');
CFG.DIAG_DIR=fullfile(CFG.MODEL_OUT,'diags');
CFG.GRID_DIR=CFG.MODEL_OUT;
CFG.FIG_DIR=fullfile(pwd,'private');
CFG.VARIABLES={'DIC'};
CFG.PHYTO_TRACERS = {'c01','c02','c03','c04','c05'};   % c06,c07 = zooplankton (confirm in data.traits)
CFG.MODEL_RANGE_LEVEL = 1;   % model level for "model only" panels in Figure 2 (1 = top layer)

% ---------------- grid / model ----------------
CFG.NX = 416;  CFG.NY = 896;  CFG.NZ = 70;
CFG.GRID_FILES  = struct('XC','XC','YC','YC','RC','RC','RF','RF','DRF','DRF','hFacC','hFacC');
CFG.DIAG_GROUPS = struct('state','state_3d_set1','tracA','tracers_3d_a','tracB','tracers_3d_b');
CFG.MODEL_EPOCH = '1992-01-01 00:00:00';
CFG.DELTAT      = 120;

% ---------------- summer climatology ----------------
CFG.SUMMER_MONTHS      = [1 2 3];        % Jan-Feb-Mar
CFG.MODEL_YEARS        = [1992 1996];    % model windows averaged into the summer mean
CFG.OBS_YEARS          = [1900 2100];    % all years; e.g. [1992 1996] = model period only
CFG.MIN_WINDOW_DAYS    = 20;             % shorter averaging windows excluded (e.g. 13.5-h Jan-1992)
CFG.MIN_SUMMER_WINDOWS = 3;              % a column needs >= this many summer windows
CFG.ALLOW_SNAPSHOTS    = false;
CFG.DIC_TREND_PER_YR   = 0;              % mmol/m3 per yr; e.g. 1.0 adjusts obs DIC to DIC_REF_YEAR
CFG.DIC_REF_YEAR       = 1994;

% ---------------- spatial matching ----------------
CFG.MAX_DIST_KM         = 10;
CFG.CROSSING_SAMPLES    = 6;
CFG.STATION_IN_DRY_CELL = 'allow_if_near';     % 'allow_if_near' | 'reject'
CFG.SURFACE_POLICY      = 'top_cell';          % 'top_cell' | 'exclude'
CFG.BOTTOM_POLICY       = 'bottom_cell';       % 'bottom_cell' | 'exclude'
CFG.BOTTOM_TOL_M        = 0;
CFG.EXCLUDE_BOXES       = zeros(0,4);          % rows [lon1 lon2 lat1 lat2]

% ---------------- figure-statistics settings (cheap to change) ----------------
CFG.DEPTH_BINS           = [0 10 25 50 100 200 300 500 750 1000 1500 2000 3000 4000 6000];
CFG.FIG3_DEPTH_BAND      = [0 100];
CFG.FIG3_AGGREGATE       = 'station';          % 'station' | 'none'
CFG.SHELF_DEPTH_M        = 1000;
CFG.REGIONS = struct( ...
    'name', {'Amundsen',   'Bellingshausen', 'W. Antarctic Peninsula'}, ...
    'lon',  {[-135 -100],  [-100 -78],       [-78 -55]}, ...
    'lat',  {[-78 -60],    [-78 -60],        [-78 -60]});
CFG.FIG4_SPLIT           = 'none';             % 'none' | 'region' | 'shelf'
CFG.FIG4_SPREAD          = 'iqr';              % 'iqr' | 'std'

% ---------------- QC and units ----------------
CFG.GLODAP_ACCEPT_FLAGS    = [2 6];
CFG.GLODAP_REQUIRE_QC1     = true;
CFG.MISSING_SENTINEL       = -999;
CFG.DENSITY_POLICY         = 'rhoConst';       % 'rhoConst' | 'sigma0' | 'constant'
CFG.RHO_CONSTANT           = 1027.5;
CFG.ALLOW_UNVERIFIED_UNITS = false;            % true = also use mappings with no unit at all
CFG.ACCEPT_STANDARD_UNITS  = true;             % use each source's standard unit where not documented (flagged in Fig 2)
CFG.SHERRELL_FE_UNIT       = 'nmol/kg';
CFG.UNIT_OVERRIDES         = struct();         % e.g. CFG.UNIT_OVERRIDES.GLODAPv3__ChlTot = 'ug/kg';

% ---------------- run control ----------------
CFG.AUDIT_PRINT_README_LINES = 14;
CFG.USE_CACHE  = false;
CFG.CACHE_FILE = fullfile(tempdir, 'ABSv1_JFM_state.mat');
fprintf('CFG ready: %d tracers | summer months %s | model %d-%d | obs years %d-%d\n', numel(CFG.VARIABLES), ...
    mat2str(CFG.SUMMER_MONTHS), CFG.MODEL_YEARS(1), CFG.MODEL_YEARS(2), CFG.OBS_YEARS(1), CFG.OBS_YEARS(2));



assert(isfolder(CFG.OBS_ROOT) && isfolder(CFG.DIAG_DIR) && isfile(fullfile(CFG.INPUT_DIR,'data')), ...
    'Set ABS_OBS, ABS_OUTPUT and ABS_INPUT before running.')
S=abs_prepare_state(CFG);
D=S.M(S.M.var=="DIC",:);
assert(height(D)>0);
D.time.Format='yyyy-MM-dd HH:mm:ss';
writetable(D,'private/matched.csv');
disp(S.F_note)
fprintf('N=%d stations=%d bias=%.4f RMSE=%.4f\n',height(D),numel(unique(D.station)),mean(D.bias),sqrt(mean(D.bias.^2)));
% A private context map. Colour shows depth only in open ocean.
g=S.G;
f=figure('Visible','off','Color','w','Position',[50 50 1020 520]);
z=g.Hcol; z(~g.open)=NaN;
surface(g.lon,g.lat,zeros(size(z)),z,'EdgeColor','none'); view(2); hold on
colormap(flipud(bone(128))); cb=colorbar; ylabel(cb,'Ocean depth (m)')
plot3(D.lon,D.lat,ones(height(D),1),'o','MarkerFaceColor',[1 .46 .15],'MarkerEdgeColor','k','MarkerSize',4)
axis tight; xlabel('Longitude (degrees east)'); ylabel('Latitude (degrees north)')
title('ABS-Darwin   |   Summer DIC observations on the open-ocean grid')
exportgraphics(f,'private/domain.png','Resolution',160); close(f)
function S = abs_ensure_state(S, CFG)
if isempty(S) || ~isstruct(S) || ~isfield(S,'match_hash') || ~strcmp(S.match_hash, abs_cfg_hash(CFG,'match'))
    fprintf('[state] building state (missing, or matching settings changed) ...\n');
    S = abs_prepare_state(CFG);
elseif ~strcmp(S.stat_hash, abs_cfg_hash(CFG,'stat'))
    fprintf('[state] binning/region settings changed -> refreshing figure statistics only.\n');
    S = abs_compute_figstats(S, CFG);
end
end

function f = abs_stat_fields()
f = {'DEPTH_BINS','FIG3_DEPTH_BAND','FIG3_AGGREGATE','SHELF_DEPTH_M','REGIONS','FIG4_SPLIT', ...
     'FIG4_SPREAD','FIG5_GROUP_BY','FIG5_MIN_N_PER_GROUP','FIG5_MIN_GROUPS','FIG5_N_PROFILES'};
end

function h = abs_cfg_hash(CFG, which)
ignore = {'FIG_DIR','FIG_PREFIX','AUDIT_PRINT_README_LINES','USE_CACHE','CACHE_FILE'};
C = rmfield(CFG, intersect(fieldnames(CFG), ignore));
st = abs_stat_fields();
if strcmp(which,'match')
    C = rmfield(C, intersect(fieldnames(C), st));
else
    keep = intersect(fieldnames(C), st); C2 = struct();
    for k = 1:numel(keep), C2.(keep{k}) = C.(keep{k}); end
    C = C2;
end
h = abs_md5(jsonencode(C));
end

function h = abs_md5(str)
md = java.security.MessageDigest.getInstance('MD5');
md.update(unicode2native(char(str), 'UTF-8'));
d = typecast(md.digest(), 'uint8');
h = lower(reshape(dec2hex(d, 2)', 1, []));
end

function fp = abs_fingerprint(CFG)
parts = {abs_cfg_hash(CFG,'match')};
L = dir(fullfile(CFG.OBS_ROOT,'**','*')); L = L(~[L.isdir] & ~startsWith({L.name},'.'));
L = L(~contains({L.folder}, [filesep '.git']));
for k = 1:numel(L), parts{end+1} = sprintf('%s/%s:%d:%.6f', L(k).folder, L(k).name, L(k).bytes, L(k).datenum); end %#ok<AGROW>
D = dir(fullfile(CFG.DIAG_DIR,'**','*.meta')); D = D(~startsWith({D.name},'._'));
if isempty(D), parts{end+1} = 'diag:none';
else, parts{end+1} = sprintf('diag:%d:%.6f:%d', numel(D), max([D.datenum]), sum([D.bytes])); end
H = dir(fullfile(CFG.GRID_DIR, 'hFacC*.data'));
if ~isempty(H), parts{end+1} = sprintf('grid:%d:%.6f', H(1).bytes, H(1).datenum); end
fp = abs_md5(strjoin(parts, '|'));
end

% ------------------------------------------------------------------------
% Main preparation
% ------------------------------------------------------------------------
function S = abs_prepare_state(CFG)
tt = tic;
fprintf('\n=============== ABS-Darwin v1 : summer setup + calculations ===============\n');
fp = '';
if CFG.USE_CACHE
    fp = abs_fingerprint(CFG);
    if isfile(CFG.CACHE_FILE)
        tmp = load(CFG.CACHE_FILE, 'S');
        if isfield(tmp,'S') && isfield(tmp.S,'fingerprint') && strcmp(tmp.S.fingerprint, fp)
            S = tmp.S;
            fprintf('[cache] fingerprint %s matches -> reusing %s\n', fp, CFG.CACHE_FILE);
            if ~strcmp(S.stat_hash, abs_cfg_hash(CFG,'stat')), S = abs_compute_figstats(S, CFG); end
            return
        end
        fprintf('[cache] fingerprint differs -> recomputing.\n');
    end
end
REG          = abs_registry();
[REG, MODEL] = abs_read_model_namelists(CFG, REG);
REG          = abs_set_derived(REG, CFG);
SEL          = abs_select_vars(CFG, REG);
fprintf('[select] %d variable(s): %s\n', numel(SEL), strjoin({REG(SEL).name}, ' '));
for a = 1:numel(SEL)
    if numel(REG(SEL(a)).model_fields) > 1
        fprintf('   %s = sum of %s\n', REG(SEL(a)).name, strjoin(REG(SEL(a)).model_fields, ' + '));
    end
end
G   = abs_read_grid(CFG);
W   = abs_scan_windows(CFG, MODEL);
SRC = abs_sources(CFG);
SRC=SRC(ismember({SRC.id},{'GLODAPv3','ASPIRE1001499','PalmerLTER'}));
OBS = cell(1, numel(SRC));
fprintf('\n[obs] loading sources (read-only) from %s\n', CFG.OBS_ROOT);
for s = 1:numel(SRC)
    OBS{s} = abs_load_source(CFG, SRC(s));
    if OBS{s}.ok, fprintf('   %-14s %6d rows  %s\n', SRC(s).id, OBS{s}.n, SRC(s).file);
    else,         fprintf('   %-14s  -- not used: %s\n', SRC(s).id, OBS{s}.msg); end
end
[M, COV, LED, MAPINFO, PROF] = abs_match_all(CFG, REG, SEL, SRC, OBS, G, W, MODEL);
SUP = abs_support(REG, SEL, MAPINFO);
abs_print_report(MAPINFO, LED, SUP, W);

S = struct();
S.match_hash = abs_cfg_hash(CFG,'match');
S.created    = datetime('now');
S.REG = REG;  S.SEL = SEL;  S.MODEL = MODEL;  S.W = W;  S.SRC = SRC;
S.G   = struct('lon',G.lon,'lat',G.lat,'open',G.open,'cavity',G.cavity,'Hcol',G.Hcol);
S.M   = M;    S.COV = COV;  S.LED = LED;  S.MAPINFO = MAPINFO;  S.SUP = SUP;  S.PROF = PROF;
S.MR  = abs_model_ranges(CFG, REG, SEL, SUP, G, W);
S.season = abs_season_label(CFG.SUMMER_MONTHS);
S.F_note = sprintf('model = %s mean %d-%d (%d windows); obs = %s, years %d-%d; <= %g km open-ocean column', ...
    S.season, CFG.MODEL_YEARS(1), CFG.MODEL_YEARS(2), sum([W.summer]), S.season, CFG.OBS_YEARS(1), CFG.OBS_YEARS(2), CFG.MAX_DIST_KM);
S = abs_compute_figstats(S, CFG);
if CFG.USE_CACHE
    S.fingerprint = fp;
    save(CFG.CACHE_FILE, 'S', '-v7.3');
    fprintf('[cache] saved %s\n', CFG.CACHE_FILE);
end
fprintf('[done] state ready in %.1f s. Matched pairs: %d\n', toc(tt), height(M));
if height(M) == 0
    fprintf(2, '\n*** NO MATCHED PAIRS for the selected variables. Check the ledger above before presenting. ***\n');
end
end

function lab = abs_season_label(m)
ini = 'JFMAMJJASOND';
if isempty(m), lab = 'none'; else, lab = ini(m); end
end

function SEL = abs_select_vars(CFG, REG)
v = CFG.VARIABLES; if ischar(v), v = {v}; end
names = {REG.name}; core = find([REG.in_all]); SEL = [];
for k = 1:numel(v)
    if strcmpi(v{k}, 'ALL'), SEL = [SEL core]; continue; end %#ok<AGROW>
    idx = find(strcmpi(names, v{k}));
    if isempty(idx), warning('ABS:unknownVar', 'Unknown variable "%s" ignored.', v{k});
    else, SEL(end+1) = idx; end %#ok<AGROW>
end
SEL = unique(SEL, 'stable');
if isempty(SEL), error('ABS:noVars', 'No valid variables selected in CFG.VARIABLES.'); end
end

% ------------------------------------------------------------------------
% Variable registry: 31 Darwin tracers + THETA + SALT + derived sums
% ------------------------------------------------------------------------
function REG = abs_registry()
trc = {'DIC','NO3','NO2','NH4','PO4','FeT','SiO2','DOC','DON','DOP','DOFe','POC','PON','POP','POFe','POSi','PIC', ...
       'ALK','O2','c01','c02','c03','c04','c05','c06','c07','Chl01','Chl02','Chl03','Chl04','Chl05'};
mass = [12.011 14.007 14.007 14.007 30.974 55.845 28.086 12.011 14.007 30.974 55.845 12.011 14.007 30.974 55.845 28.086 12.011 ...
        0 31.998 12.011*ones(1,7) zeros(1,5)];
REG = abs_reg_entry('','',{},'',0,'',false,''); REG = REG([]);
for k = 1:numel(trc)
    nm = trc{k};
    if strcmp(nm,'ALK'),           u = 'meq/m3';  ut = 'meq m^{-3}';
    elseif startsWith(nm,'Chl'),   u = 'mg/m3';   ut = 'mg Chl m^{-3}';
    else,                          u = 'mmol/m3'; ut = 'mmol m^{-3}'; end
    note = '';
    switch nm
        case 'O2',   note = 'Darwin O2 = dissolved O2, mmol O2 m^-3. PTRACERS_units is printed at setup.';
        case 'FeT',  note = 'Darwin FeT = total dissolved Fe; dFe is the direct counterpart.';
        case {'DOP','DOFe','POFe','PIC'}, note = 'No observational counterpart in the catalogue.';
        case 'POP',  note = 'ASPIRE Part_P is TOTAL particulate P: proxy, not used.';
        case 'POSi', note = 'No biogenic-silica observations in the catalogue.';
        case {'c01','c02','c03','c04','c05','c06','c07'}
            note = 'Plankton functional-group carbon: no direct observational counterpart.';
        case {'Chl01','Chl02','Chl03','Chl04','Chl05'}
            note = 'Per-group chlorophyll: no direct counterpart; use ChlTot.';
        case 'NO3',  note = 'ASPIRE DIN is combined N, NOT nitrate.';
    end
    REG(end+1) = abs_reg_entry(nm, nm, {sprintf('TRAC%02d',k)}, u, mass(k), ut, true, note); %#ok<AGROW>
end
REG(end+1) = abs_reg_entry('THETA','THETA',{'THETA'},'degC',0,'\circC',true,'Potential temperature.');
REG(end+1) = abs_reg_entry('SALT','SALT',{'SALT'},'psu',0,'psu',true,'Practical salinity.');
REG(end+1) = abs_reg_entry('ChlTot','ChlTot',{},'mg/m3',0,'mg Chl m^{-3}',false, ...
    'Total chlorophyll = Chl01+...+Chl05, compared with bottle total Chl a.');
REG(end+1) = abs_reg_entry('Phyto','Phyto',{},'mmol/m3',12.011,'mmol C m^{-3}',false, ...
    'Total phytoplankton carbon (sum of CFG.PHYTO_TRACERS). No phytoplankton-carbon observations in the catalogue.');
REG(end+1) = abs_reg_entry('DIN','DIN',{},'mmol/m3',14.007,'mmol N m^{-3}',false, ...
    'NO3+NO2+NH4, compared with combined DIN (ASPIRE).');
end

function r = abs_reg_entry(name, label, fields, units, mass, units_tex, in_all, note)
r = struct('name',name,'label',label,'model_fields',{fields},'units',units,'mass',mass, ...
           'units_tex',units_tex,'in_all',in_all,'note',note,'ptr_unit','');
end

function REG = abs_set_derived(REG, CFG)
names = {REG.name};
get = @(n) REG(strcmp(names, n)).model_fields;
k = strcmp(names, 'ChlTot'); REG(k).model_fields = [get('Chl01') get('Chl02') get('Chl03') get('Chl04') get('Chl05')];
k = strcmp(names, 'DIN');    REG(k).model_fields = [get('NO3') get('NO2') get('NH4')];
pf = {};
for q = 1:numel(CFG.PHYTO_TRACERS)
    if ~any(strcmp(names, CFG.PHYTO_TRACERS{q})), error('ABS:phyto', 'Unknown tracer "%s" in CFG.PHYTO_TRACERS', CFG.PHYTO_TRACERS{q}); end
    pf = [pf get(CFG.PHYTO_TRACERS{q})]; %#ok<AGROW>
end
k = strcmp(names, 'Phyto'); REG(k).model_fields = pf;
end

% ------------------------------------------------------------------------
% Namelists (read-only)
% ------------------------------------------------------------------------
function [REG, MODEL] = abs_read_model_namelists(CFG, REG)
MODEL = struct('epoch', datetime(CFG.MODEL_EPOCH,'InputFormat','yyyy-MM-dd HH:mm:ss'), ...
    'deltaT', CFG.DELTAT, 'rhoConst', NaN, 'rho_source', '', 'ptr_names', {{}}, 'ptr_units', {{}});
fprintf('[namelists] %s\n', CFG.INPUT_DIR);
txt = abs_nml_text(fullfile(CFG.INPUT_DIR, 'data'));
if ~isempty(txt)
    rc = abs_nml_num(txt,'rhoConst'); rn = abs_nml_num(txt,'rhoNil');
    dt = abs_nml_num(txt,'deltaT'); if ~isfinite(dt), dt = abs_nml_num(txt,'deltaTtracer'); end
    if isfinite(rc), MODEL.rhoConst = rc; MODEL.rho_source = 'data: rhoConst';
    elseif isfinite(rn), MODEL.rhoConst = rn; MODEL.rho_source = 'data: rhoNil (rhoConst defaults to rhoNil)'; end
    if isfinite(dt)
        if dt ~= CFG.DELTAT, warning('ABS:deltaT','data deltaT=%g differs from CFG.DELTAT=%g; using data.', dt, CFG.DELTAT); end
        MODEL.deltaT = dt;
    end
else
    fprintf('   data not found -> using CFG.DELTAT and default density\n');
end
if ~isfinite(MODEL.rhoConst)
    MODEL.rhoConst = 999.8; MODEL.rho_source = 'MITgcm default rhoNil = 999.8 (not set in data)';
end
fprintf('   deltaT = %g s | rho for per-kg conversion = %.2f kg/m3 (%s) | policy = %s\n', ...
    MODEL.deltaT, MODEL.rhoConst, MODEL.rho_source, CFG.DENSITY_POLICY);
cal = abs_nml_text(fullfile(CFG.INPUT_DIR, 'data.cal'));
if ~isempty(cal)
    sd = regexp(cal, '(?i)startDate_1\s*=\s*(\d{8})', 'tokens', 'once');
    if ~isempty(sd)
        d = datetime(sd{1}, 'InputFormat', 'yyyyMMdd');
        fprintf('   data.cal startDate_1 = %s | CFG.MODEL_EPOCH = %s\n', char(d), char(MODEL.epoch));
        if d ~= dateshift(MODEL.epoch, 'start', 'day')
            warning('ABS:epoch','data.cal startDate_1 differs from CFG.MODEL_EPOCH; times use CFG.MODEL_EPOCH.');
        end
    end
end
ptr = abs_nml_text(fullfile(CFG.INPUT_DIR, 'data.ptracers'));
if ~isempty(ptr)
    tk = regexp(ptr, '(?i)PTRACERS_names\s*\(\s*(\d+)\s*\)\s*=\s*''([^'']*)''', 'tokens');
    tu = regexp(ptr, '(?i)PTRACERS_units\s*\(\s*(\d+)\s*\)\s*=\s*''([^'']*)''', 'tokens');
    for k = 1:numel(tk), MODEL.ptr_names{str2double(tk{k}{1})} = strtrim(tk{k}{2}); end
    for k = 1:numel(tu), MODEL.ptr_units{str2double(tu{k}{1})} = strtrim(tu{k}{2}); end
end
if isempty(MODEL.ptr_names)
    fprintf('   data.ptracers names not parsed -> using the verified default order (TRAC01=DIC ... TRAC31=Chl05)\n');
else
    nrm = @(x) regexprep(lower(regexprep(char(x),'[^A-Za-z0-9]','')), '(?<=[a-z])0+(?=\d)', '');
    pn = cellfun(nrm, MODEL.ptr_names, 'UniformOutput', false);
    for k = 1:numel(REG)
        f = REG(k).model_fields;
        if numel(f) ~= 1 || ~startsWith(f{1}, 'TRAC'), continue; end
        hit = find(strcmp(pn, nrm(REG(k).name)));
        if numel(hit) == 1
            nf = sprintf('TRAC%02d', hit);
            if ~strcmp(nf, f{1}), warning('ABS:ptrOrder','%s is %s in data.ptracers (default %s); using data.ptracers.', REG(k).name, nf, f{1}); end
            REG(k).model_fields = {nf};
            if hit <= numel(MODEL.ptr_units) && ~isempty(MODEL.ptr_units{hit}), REG(k).ptr_unit = MODEL.ptr_units{hit}; end
        else
            warning('ABS:ptrMissing','%s not found uniquely in data.ptracers; keeping default %s.', REG(k).name, f{1});
        end
    end
    ko = find(strcmp({REG.name},'O2'));
    fprintf('   data.ptracers parsed (%d names). O2 -> %s, PTRACERS_units = "%s"\n', numel(pn), REG(ko).model_fields{1}, REG(ko).ptr_unit);
end
dg = abs_nml_text(fullfile(CFG.INPUT_DIR, 'data.diagnostics'));
if ~isempty(dg)
    fn = regexp(dg, '(?i)fileName\s*\(\s*(\d+)\s*\)\s*=\s*''([^'']*)''', 'tokens');
    fr = regexp(dg, '(?i)frequency\s*\(\s*(\d+)\s*\)\s*=\s*([-+0-9.eEdD]+)', 'tokens');
    ph = regexp(dg, '(?i)timePhase\s*\(\s*(\d+)\s*\)\s*=\s*([-+0-9.eEdD]+)', 'tokens');
    frq = containers.Map('KeyType','double','ValueType','double'); phs = containers.Map('KeyType','double','ValueType','double');
    for k = 1:numel(fr), frq(str2double(fr{k}{1})) = abs_str2num(fr{k}{2}); end
    for k = 1:numel(ph), phs(str2double(ph{k}{1})) = abs_str2num(ph{k}{2}); end
    for k = 1:numel(fn)
        id = str2double(fn{k}{1}); f = NaN; p = NaN;
        if isKey(frq,id), f = frq(id); end
        if isKey(phs,id), p = phs(id); end
        kind = 'time-average'; if f < 0, kind = 'SNAPSHOT'; end
        fprintf('   data.diagnostics #%d %-16s frequency=%g s timePhase=%g -> %s\n', id, fn{k}{2}, f, p, kind);
    end
end
end

function txt = abs_nml_text(f)
txt = '';
if ~isfile(f), return; end
L = splitlines(string(fileread(f)));
L = L(~startsWith(strtrim(L), ["#","!"]));
txt = char(strjoin(L, newline));
end

function v = abs_nml_num(txt, name)
tok = regexp(txt, ['(?i)(?<![A-Za-z0-9_])' name '\s*=\s*([-+0-9.eEdD]+)'], 'tokens', 'once');
v = NaN; if ~isempty(tok), v = abs_str2num(tok{1}); end
end

function v = abs_str2num(s)
v = str2double(regexprep(s, '[dD]', 'e'));
end

% ------------------------------------------------------------------------
% MDS meta / grid / windows / column reads
% ------------------------------------------------------------------------
function m = abs_parse_meta(f)
txt = fileread(f);
m = struct('dims',[],'prec','float32','nrec',NaN,'iter',NaN,'timeInterval',[],'fldList',{{}});
tok = regexp(txt, 'dimList\s*=\s*\[([^\]]*)\]', 'tokens', 'once');
if ~isempty(tok), dl = sscanf(strrep(tok{1}, ',', ' '), '%f'); m.dims = dl(1:3:end)'; end
tok = regexp(txt, 'dataprec\s*=\s*\[\s*''(\w+)''', 'tokens', 'once');
if ~isempty(tok), m.prec = lower(tok{1}); end
tok = regexp(txt, 'nrecords\s*=\s*\[\s*([0-9]+)', 'tokens', 'once');
if ~isempty(tok), m.nrec = str2double(tok{1}); end
tok = regexp(txt, 'timeStepNumber\s*=\s*\[\s*([0-9]+)', 'tokens', 'once');
if ~isempty(tok), m.iter = str2double(tok{1}); end
tok = regexp(txt, 'timeInterval\s*=\s*\[([^\]]*)\]', 'tokens', 'once');
if ~isempty(tok), m.timeInterval = sscanf(strrep(tok{1}, ',', ' '), '%f')'; end
tok = regexp(txt, 'fldList\s*=\s*\{(.*?)\}', 'tokens', 'once');
if ~isempty(tok)
    nm = regexp(tok{1}, '''([^'']*)''', 'tokens');
    m.fldList = cellfun(@(c) strtrim(c{1}), nm, 'UniformOutput', false);
end
end

function x = abs_read_grid_field(CFG, name, shape, outclass)
L = dir(fullfile(CFG.GRID_DIR, [name '*.meta'])); L = L(~startsWith({L.name}, '._'));
ex = strcmp({L.name}, [name '.meta']);
if any(ex), L = L(ex); end
if isempty(L), error('ABS:grid', 'Grid file %s.meta not found in %s', name, CFG.GRID_DIR); end
mp = fullfile(L(1).folder, L(1).name); m = abs_parse_meta(mp);
dp = [mp(1:end-5) '.data'];
fid = fopen(dp, 'r', 'ieee-be');
if fid < 0, error('ABS:grid', 'Cannot open %s', dp); end
c = onCleanup(@() fclose(fid));
x = fread(fid, inf, [m.prec '=>' outclass]);
if ~isempty(shape)
    n = prod(shape);
    if numel(x) < n, error('ABS:grid', '%s has %d values, expected %d', dp, numel(x), n); end
    x = reshape(x(1:n), shape);
end
end

function G = abs_read_grid(CFG)
fprintf('[grid] %s\n', CFG.GRID_DIR);
nx = CFG.NX; ny = CFG.NY; nz = CFG.NZ; F = CFG.GRID_FILES;
G = struct();
G.lon = abs_read_grid_field(CFG, F.XC, [nx ny], 'double');
G.lon(G.lon > 180) = G.lon(G.lon > 180) - 360;
G.lat = abs_read_grid_field(CFG, F.YC, [nx ny], 'double');
G.RC  = abs_read_grid_field(CFG, F.RC,  [], 'double'); G.RC  = G.RC(:);
G.RF  = abs_read_grid_field(CFG, F.RF,  [], 'double'); G.RF  = G.RF(:);
G.DRF = abs_read_grid_field(CFG, F.DRF, [], 'double'); G.DRF = G.DRF(:);
if numel(G.RC) ~= nz || numel(G.DRF) ~= nz || numel(G.RF) ~= nz+1
    error('ABS:grid', 'Vertical grid sizes RC=%d DRF=%d RF=%d do not match NZ=%d', numel(G.RC), numel(G.DRF), numel(G.RF), nz);
end
G.hFacC  = abs_read_grid_field(CFG, F.hFacC, [nx ny nz], 'single');
G.open   = G.hFacC(:,:,1) > 0;
G.cavity = any(G.hFacC > 0, 3) & ~G.open;
G.Hcol   = zeros(nx, ny);
for k = 1:nz, G.Hcol = G.Hcol + double(G.hFacC(:,:,k)) * G.DRF(k); end
G.bw = 0.1; G.blat0 = floor(min(G.lat(:))/G.bw)*G.bw;
nb = floor((max(G.lat(:)) - G.blat0)/G.bw) + 1;
b  = floor((G.lat(:) - G.blat0)/G.bw) + 1;
N  = numel(G.lat);
G.bucket_all  = accumarray(b, (1:N)', [nb 1], @(v) {v});
oi = find(G.open(:));
G.bucket_open = accumarray(b(oi), oi, [nb 1], @(v) {v});
fprintf('   %dx%dx%d | open-ocean columns %d | ice-shelf cavity columns %d | depth %.0f-%.0f m\n', ...
    nx, ny, nz, sum(G.open(:)), sum(G.cavity(:)), -G.RF(1), -G.RF(end));
end

function W = abs_scan_windows(CFG, MODEL)
fprintf('\n[windows] parsing .meta in %s (recursive, AppleDouble ._* ignored)\n', CFG.DIAG_DIR);
grp = struct2cell(CFG.DIAG_GROUPS)';
recs = struct('group',{},'meta',{},'data',{},'t0s',{},'t1s',{},'iter',{},'flds',{},'prec',{},'bytes',{},'snap',{},'ok',{},'msg',{});
for g = 1:numel(grp)
    L = dir(fullfile(CFG.DIAG_DIR, '**', [grp{g} '.*.meta']));
    if ~isempty(L), L = L(~startsWith({L.name}, '._')); end
    fprintf('   %-16s %d meta file(s)\n', grp{g}, numel(L));
    for f = 1:numel(L)
        mp = fullfile(L(f).folder, L(f).name); m = abs_parse_meta(mp);
        r = struct('group',grp{g},'meta',mp,'data',[mp(1:end-5) '.data'],'t0s',NaN,'t1s',NaN,'iter',m.iter, ...
                   'flds',{m.fldList},'prec',m.prec,'bytes',4,'snap',false,'ok',true,'msg','');
        if strcmp(m.prec, 'float64'), r.bytes = 8; end
        if numel(m.dims) < 3 || any(m.dims(1:3) ~= [CFG.NX CFG.NY CFG.NZ]), r.ok = false; r.msg = 'dims differ from grid'; end
        if r.ok && ~isfile(r.data), r.ok = false; r.msg = 'missing .data'; end
        if r.ok
            d = dir(r.data); expect = CFG.NX*CFG.NY*CFG.NZ*m.nrec*r.bytes;
            if d.bytes ~= expect, r.ok = false; r.msg = sprintf('size %d B, expected %d B', d.bytes, expect); end
        end
        if r.ok && m.nrec ~= numel(m.fldList), r.ok = false; r.msg = 'nrecords ~= nFlds (multi-time file not supported)'; end
        if numel(m.timeInterval) >= 2
            r.t0s = m.timeInterval(1); r.t1s = m.timeInterval(2);
        else
            r.snap = true; r.t0s = m.iter * MODEL.deltaT; r.t1s = r.t0s;
        end
        recs(end+1) = r; %#ok<AGROW>
    end
end
W = struct('t0s',{},'t1s',{},'t0',{},'t1',{},'mid',{},'dur_days',{},'iter',{},'snapshot',{},'groups',{}, ...
           'accepted',{},'reason',{},'summer',{});
if isempty(recs)
    fprintf(2, '   *** no diagnostics found: nothing can be matched ***\n'); return
end
keys = arrayfun(@(r) sprintf('%.3f_%.3f', r.t0s, r.t1s), recs, 'UniformOutput', false);
[uk, ~, ic] = unique(keys);
for k = 1:numel(uk)
    rr = recs(ic == k); okr = rr([rr.ok]); bad = rr(~[rr.ok]);
    [~, firstg] = unique({okr.group}, 'stable'); ndup = numel(okr) - numel(firstg); okr = okr(firstg);
    w = struct();
    w.t0s = rr(1).t0s; w.t1s = rr(1).t1s;
    w.t0 = MODEL.epoch + seconds(w.t0s); w.t1 = MODEL.epoch + seconds(w.t1s);
    w.mid = w.t0 + (w.t1 - w.t0)/2;
    w.dur_days = (w.t1s - w.t0s)/86400; w.iter = max([rr.iter]); w.snapshot = rr(1).snap;
    w.groups = rmfield(okr, {'t0s','t1s','snap','ok','msg'});
    if w.snapshot, w.accepted = CFG.ALLOW_SNAPSHOTS; w.reason = 'snapshot';
    elseif w.dur_days < CFG.MIN_WINDOW_DAYS, w.accepted = false; w.reason = sprintf('short window (%.2f d)', w.dur_days);
    else, w.accepted = true; w.reason = 'ok'; end
    if isempty(okr), w.accepted = false; w.reason = 'no readable files'; end
    if ~isempty(bad), w.reason = [w.reason '; skipped: ' strjoin(unique({bad.msg}), ', ')]; end
    if ndup > 0, w.reason = sprintf('%s; %d duplicate file(s) ignored', w.reason, ndup); end
    w.summer = w.accepted && ismember(w.mid.Month, CFG.SUMMER_MONTHS) && ...
               w.mid.Year >= CFG.MODEL_YEARS(1) && w.mid.Year <= CFG.MODEL_YEARS(2);
    W(end+1) = w; %#ok<AGROW>
end
[~, o] = sort([W.t1s]); W = W(o);
fprintf('   %3s  %-16s  %-16s  %9s  %10s  %-6s  %s\n', '#', 'window start', 'window end', 'duration', 'iter', 'summer', 'status');
for k = 1:numel(W)
    dstr = sprintf('%.2f d', W(k).dur_days); if W(k).dur_days < 1, dstr = sprintf('%.1f h', W(k).dur_days*24); end
    sm = ''; if W(k).summer, sm = 'USED'; end
    fprintf('   %3d  %-16s  %-16s  %9s  %10d  %-6s  %s\n', k, char(W(k).t0,'yyyy-MM-dd HH:mm'), char(W(k).t1,'yyyy-MM-dd HH:mm'), ...
        dstr, W(k).iter, sm, W(k).reason);
end
acc = [W.accepted]; sw = [W.summer];
fprintf('   -> %d window(s): %d accepted, %d excluded, %d used for the %s summer mean\n', numel(W), sum(acc), sum(~acc), ...
    sum(sw), abs_season_label(CFG.SUMMER_MONTHS));
if any(sw)
    yrs = arrayfun(@(w) w.mid.Year, W(sw)); mos = arrayfun(@(w) w.mid.Month, W(sw));
    for y = unique(yrs)
        fprintf('      %d: months %s\n', y, mat2str(mos(yrs == y)));
    end
else
    fprintf(2, '   *** no summer windows: check SUMMER_MONTHS / MODEL_YEARS / MIN_WINDOW_DAYS ***\n');
end
end

function st = abs_fill_profiles(PC, W, w, field, ij, CFG)
st = false(size(ij,1), 1); gi = 0;
for g = 1:numel(W(w).groups)
    if any(strcmp(W(w).groups(g).flds, field)), gi = g; break; end
end
if gi == 0, return; end
Gr = W(w).groups(gi); fidx = find(strcmp(Gr.flds, field), 1);
fid = fopen(Gr.data, 'r', 'ieee-be');
if fid < 0, return; end
c = onCleanup(@() fclose(fid));
% One contiguous record read per window avoids thousands of disk seeks.
assert(fseek(fid,(fidx-1)*CFG.NX*CFG.NY*CFG.NZ*Gr.bytes,'bof')==0)
V=reshape(fread(fid,CFG.NX*CFG.NY*CFG.NZ,[Gr.prec '=>single']),CFG.NX,CFG.NY,CFG.NZ);
for q = 1:size(ij,1)
    key = sprintf('%d|%s|%d|%d', w, field, ij(q,1), ij(q,2));
    if ~isKey(PC, key)
        PC(key) = double(squeeze(V(ij(q,1),ij(q,2),:)));
    end
    st(q) = true;
end
end

function prof = abs_read_column(fid, bytes, prec, nx, ny, nz, fidx, i, j)
base = ((fidx-1)*nx*ny*nz + (j-1)*nx + (i-1)) * bytes;
fseek(fid, base, 'bof');
prof = fread(fid, nz, [prec '=>double'], (nx*ny-1)*bytes);
if numel(prof) < nz, prof(end+1:nz) = NaN; end
end

function abs_column_means(CMC, PC, W, SW, R, ij, CFG)
% Summer-mean profile per column: mean over summer windows in which every
% field of R is present. Stored in CMC('<var>|i|j') = struct(prof, nwin).
key = arrayfun(@(q) sprintf('%s|%d|%d', R.name, ij(q,1), ij(q,2)), (1:size(ij,1))', 'UniformOutput', false);
need = find(~cellfun(@(k) isKey(CMC, k), key));
if isempty(need), return; end
fields = R.model_fields;
st = false(numel(need), numel(SW), numel(fields));
for a = 1:numel(SW)
    for f = 1:numel(fields)
        st(:, a, f) = abs_fill_profiles(PC, W, SW(a), fields{f}, ij(need,:), CFG);
    end
end
for q = 1:numel(need)
    acc = zeros(CFG.NZ, 1); nw = 0;
    for a = 1:numel(SW)
        if ~all(st(q, a, :)), continue; end
        p = zeros(CFG.NZ, 1);
        for f = 1:numel(fields), p = p + PC(sprintf('%d|%s|%d|%d', SW(a), fields{f}, ij(need(q),1), ij(need(q),2))); end
        acc = acc + p; nw = nw + 1;
    end
    if nw > 0, pr = acc / nw; else, pr = nan(CFG.NZ, 1); end
    CMC(key{need(q)}) = struct('prof', pr, 'nwin', nw);
end
end

function g = abs_col_geom(G, i, j)
h = double(squeeze(G.hFacC(i,j,:))); h = h(:); wet = h > 0;
g = struct('ok',false,'contig',false,'kt',NaN,'kb',NaN,'ztop',NaN,'zbot',NaN,'zc',[]);
g.kt = find(wet, 1, 'first'); g.kb = find(wet, 1, 'last');
if isempty(g.kt), g.kt = NaN; g.kb = NaN; return; end
g.ok = true; g.contig = all(wet(g.kt:g.kb));
RF = G.RF; DRF = G.DRF; zc = -G.RC;
if g.kt == 1, ztop = 0; else, ztop = -RF(g.kt) + (1 - h(g.kt))*DRF(g.kt); end
if g.kb > g.kt
    zbot = -RF(g.kb) + h(g.kb)*DRF(g.kb);
    zc(g.kt) = 0.5*(ztop + (-RF(g.kt+1)));
    zc(g.kb) = 0.5*(-RF(g.kb) + zbot);
else
    zbot = ztop + h(g.kt)*DRF(g.kt);
    zc(g.kt) = 0.5*(ztop + zbot);
end
g.ztop = ztop; g.zbot = zbot; g.zc = zc;
end

function [val, code] = abs_place(prof, g, d, CFG)
val = NaN;
if ~g.ok, code = 'no_wet_levels'; return; end
if ~g.contig, code = 'non_contiguous_column'; return; end
kt = g.kt; kb = g.kb; zc = g.zc;
if d < g.ztop - 0.5, code = 'above_water_top'; return; end
if d > g.zbot + CFG.BOTTOM_TOL_M, code = 'below_model_bottom'; return; end
if d < zc(kt)
    if strcmpi(CFG.SURFACE_POLICY, 'top_cell'), val = prof(kt); code = 'top_cell'; else, code = 'surface_excluded'; return; end
elseif d > zc(kb)
    if strcmpi(CFG.BOTTOM_POLICY, 'bottom_cell'), val = prof(kb); code = 'bottom_cell'; else, code = 'bottom_excluded'; return; end
elseif kt == kb
    val = prof(kt); code = 'interp';
else
    val = interp1(zc(kt:kb), prof(kt:kb), d, 'linear'); code = 'interp';
end
if ~isfinite(val), val = NaN; code = 'model_nan'; end
end

% ------------------------------------------------------------------------
% Station -> open-ocean wet column
% ------------------------------------------------------------------------
function idx = abs_bucket_idx(G, B, lat0, dlat)
b1 = max(1, floor((lat0 - dlat - G.blat0)/G.bw) + 1);
b2 = min(numel(B), floor((lat0 + dlat - G.blat0)/G.bw) + 1);
if b2 < b1, idx = zeros(0,1); else, idx = vertcat(B{b1:b2}); end
end

function d = abs_hav(lon1, lat1, lon2, lat2)
dl = deg2rad(lat2 - lat1); dn = deg2rad(lon2 - lon1);
a = sin(dl/2).^2 + cos(deg2rad(lat1)).*cos(deg2rad(lat2)).*sin(dn/2).^2;
d = 2*6371*asin(min(1, sqrt(a)));
end

function p = abs_nearest_any(G, lon0, lat0, dlat)
cand = abs_bucket_idx(G, G.bucket_all, lat0, max(dlat, 0.1));
p = [];
if isempty(cand), return; end
[~, k] = min(abs_hav(lon0, lat0, G.lon(cand), G.lat(cand)));
p = cand(k);
end

function r = abs_map_station(lon0, lat0, G, CFG)
r = struct('i',NaN,'j',NaN,'dist',NaN,'status','no_wet_column_within_dist','dry_station_cell',false);
dlat = CFG.MAX_DIST_KM/111 + 0.02;
cand = abs_bucket_idx(G, G.bucket_open, lat0, dlat);
if isempty(cand), return; end
[dmin, kmin] = min(abs_hav(lon0, lat0, G.lon(cand), G.lat(cand)));
if dmin > CFG.MAX_DIST_KM, return; end
tgt = cand(kmin);
ns  = max(2, CFG.CROSSING_SAMPLES);
seq = false(1, ns+1);
own = abs_nearest_any(G, lon0, lat0, dlat);
seq(1) = ~isempty(own) && G.open(own);
r.dry_station_cell = ~seq(1);
if r.dry_station_cell && strcmpi(CFG.STATION_IN_DRY_CELL, 'reject'), r.status = 'station_cell_dry'; return; end
for q = 1:ns-1
    f = q/ns;
    p = abs_nearest_any(G, (1-f)*lon0 + f*G.lon(tgt), (1-f)*lat0 + f*G.lat(tgt), dlat);
    seq(q+1) = ~isempty(p) && G.open(p);
end
seq(end) = true;
if any(seq(1:end-1) & ~seq(2:end)), r.status = 'land_or_ice_crossing'; return; end
[r.i, r.j] = ind2sub(size(G.lon), tgt); r.dist = dmin; r.status = 'ok';
end

% ------------------------------------------------------------------------
% Observation sources (column patterns are regexes on header names
% lower-cased with non-alphanumerics removed; SECTION 2 prints matches)
% ------------------------------------------------------------------------
function SRC = abs_sources(CFG)
C = {};
NUT  = struct('NO3','^(nitrate|no3)', 'NO2','^(nitrite|no2)', 'NH4','^(ammonium|ammonia|nh4|nh3)', ...
              'PO4','^(phosphate|po4|srp)', 'SiO2','^(silicate|silicicacid|sioh4|sio4|sio3|silica|si$)');
NUTX = struct('NO3','(nitrite|no2|plus|nn|nox)', 'NO2','(plus|nitrate|no3)', 'NH4','', 'PO4','', 'SiO2','(biogenic|bsi|bio|part|lsi)');

s = abs_src_template();
s.id = 'GLODAPv3'; s.label = 'GLODAPv3 ABS subset (bottle)';
s.file = '01_carbonate_system_oxygen/GLODAPv3/GLODAPv3_ABS_subset.csv';
s.lat = '^latitude$'; s.lon = '^longitude$'; s.depth = '^depth$';
s.time_mode = 'ymdhm'; s.time_cols = {'^year$','^month$','^day$','^hour$','^minute$'};
s.cruise = '^(expocode|cruise)$'; s.station = '^station$'; s.cast = '^cast$'; s.sigma0 = '^sigma0$'; s.qc_style = 'glodap';
s.vars = [abs_map('THETA','^theta$','','degC','verified','direct','GLODAP theta (potential T)') ...
          abs_map('SALT','^salinity$','','psu','verified','direct','salinityf / salinityqc applied') ...
          abs_map('NO3','^nitrate$','','umol/kg','verified','direct','') ...
          abs_map('NO2','^nitrite$','','umol/kg','verified','direct','') ...
          abs_map('PO4','^phosphate$','','umol/kg','verified','direct','') ...
          abs_map('SiO2','^silicate$','','umol/kg','verified','direct','') ...
          abs_map('DIC','^tco2$','','umol/kg','verified','direct','') ...
          abs_map('ALK','^talk$','','umol/kg','verified','direct','umol/kg of charge = ueq/kg') ...
          abs_map('O2','^oxygen$','','umol/kg','verified','direct','') ...
          abs_map('DOC','^doc$','','umol/kg','standard','direct','standard GLODAP unit assumed') ...
          abs_map('DON','^don$','','umol/kg','standard','direct','standard GLODAP unit assumed') ...
          abs_map('ChlTot','^chla$','','ug/kg','standard','direct','standard GLODAP unit assumed')];
s.note = 'No NH4 in GLODAP. Cruises 1974-2018.';
C{end+1} = s;

s = abs_src_template();
s.id = 'PalmerLTER'; s.label = 'Palmer LTER merged discrete (1991-2025)';
s.file = '01_carbonate_system_oxygen/Palmer_LTER/AntarcticaLTERcompiledData_Station_forEDI_Jan2026.csv';
s.eml  = '01_carbonate_system_oxygen/Palmer_LTER/knb-lter-pal.311.2.xml';
s.dup_files = {'02_macronutrients/Palmer_LTER/AntarcticaLTERcompiledData_Station_forEDI_Jan2026.csv', ...
               '04_organic_matter_particulates/Palmer_LTER/AntarcticaLTERcompiledData_Station_forEDI_Jan2026.csv'};
s.lat = '^latitude'; s.lon = '^longitude'; s.depth = '^depth';
s.time_cols = {'^datetimegmt','^datetime','^dategmt','^date'};
s.cruise = '^(cruise|studyname|year)$'; s.station = '^(event|station|gridstation|stationname)'; s.cast = '^cast';
s.vars = [abs_map('THETA','^(potentialtemperature|pottemp|potemp|theta|temperature)$','','degC','assumed','direct','in-situ T as theta (Palmer depth <= 230 m, difference < 0.01 C)') ...
          abs_map('SALT','^(salinity|psal)','','psu','assumed','direct','') ...
          abs_map('NO3',NUT.NO3,NUTX.NO3,'','unverified','direct','combined NO3+NO2 columns are excluded') ...
          abs_map('NO2',NUT.NO2,NUTX.NO2,'','unverified','direct','') ...
          abs_map('NH4',NUT.NH4,NUTX.NH4,'','unverified','direct','') ...
          abs_map('PO4',NUT.PO4,NUTX.PO4,'','unverified','direct','') ...
          abs_map('SiO2',NUT.SiO2,NUTX.SiO2,'','unverified','direct','') ...
          abs_map('DIC','^(dic|dic1|dic2|tco2|dissolvedinorganiccarbon)$','','','unverified','direct','most-populated column, gaps filled from same-unit replicates') ...
          abs_map('ALK','^(alkalinity|alkalinity1|alkalinity2|alk|talk|ta)$','','','unverified','direct','most-populated column, gaps filled from same-unit replicates') ...
          abs_map('O2','^(oxygen|o2|o2umolperl|o2mlperl|dissolvedoxygen)$','','','unverified','direct','most-populated O2 column') ...
          abs_map('DOC','^(doc|dissolvedorganiccarbon)$','','','unverified','direct','') ...
          abs_map('POC','^(poc|particulateorganiccarbon)$','','','unverified','direct','POC ug/L -> /12.011') ...
          abs_map('PON','^(pon|pn|n|particulatenitrogen|particulateorganicnitrogen)$','','','unverified','direct','README: column "N" after POC') ...
          abs_map('ChlTot','^(chlorophyll|chla|chl|chlorophylla|tchla)$','','','unverified','direct','total Chl a (fluorometric, gaps from HPLC Chl a)')];
s.note = 'Units resolved from header text or the EML attribute list.';
C{end+1} = s;

s = abs_src_template();
s.id = 'ASPIRE1001499'; s.label = 'ASPIRE upper-water-column inventories (BCO-DMO 1001499)';
s.file = '01_carbonate_system_oxygen/ASPIRE_carbon_budget_Yager2016/1001499_v1_aspire_upper_water_column_inventories.csv';
s.dup_files = {'02_macronutrients/ASPIRE_nutrient_profiles/1001499_v1_aspire_upper_water_column_inventories.csv', ...
               '04_organic_matter_particulates/ASPIRE_carbon_budget_Yager2016/1001499_v1_aspire_upper_water_column_inventories.csv'};
s.lat = '^lat$'; s.lon = '^lon$'; s.depth = '^depth$'; s.time_cols = {'^date$'};
s.station = '^station$'; s.cast = '^cast$'; s.cruise_const = 'NBP10-05 (ASPIRE)'; s.nominal_years = [2010 2011];
s.vars = [abs_map('THETA','^potentemp$','','degC','assumed','direct','') ...
          abs_map('SALT','^salinity$','','psu','assumed','direct','') ...
          abs_map('DIC','^dic$','','umol/kg','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('DIN','^din$','','umol/L','standard','direct','COMBINED N: derived DIN only, never NO3') ...
          abs_map('PO4','^dip$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('SiO2','^sio4$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('POC','^poc$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('PON','^pon$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('POP','^partp$','','umol/L','unverified','proxy','TOTAL particulate P, not POP') ...
          abs_map('DOC','^doc$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('DON','^don$','','umol/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('ChlTot','^chla$','','ug/L','standard','direct','standard BCO-DMO unit assumed')];
s.note = 'No ALK in this file. Dec 2010 - Jan 2011, upper 100 m.';
C{end+1} = s;

s = abs_src_template();
s.id = 'ASPIREunderway'; s.label = 'ASPIRE underway DO (Mu 2014), 5 m intake';
s.file = '01_carbonate_system_oxygen/ASPIRE_underway_pCO2_DO_Mu2014/*.csv';
s.lat = '^(lat|latitude)'; s.lon = '^(lon|long|longitude)'; s.depth = '^(depth|depthm)$'; s.depth_const = 5;
s.time_mode = 'jday'; s.time_cols = {'^julianday'}; s.jday_year = 2010;
s.cruise_const = 'NBP10-05 underway'; s.station_round = 0.05;
s.vars = abs_map('O2','^do$','','umol/L','verified','direct','optode; README unit umol/L');
s.note = 'Surface underway (5 m). Julian day counted from 1 Jan 2010 (days > 365 fall in Jan 2011).';
C{end+1} = s;

s = abs_src_template();
s.id = 'CHINARE38'; s.label = '38th CHINARE ASP nutrients (transcribed)';
s.file = '02_macronutrients/CHINARE38_nutrient_study/CHINARE38_ASP_nutrients.csv';
s.lat = '^latitude$'; s.lon = '^longitude$'; s.depth = '^sampledepthm$';
s.time_cols = {'^(date|samplingdate|sampledate|datetime|time)'}; s.station = '^(station|stationid|stn)';
s.cruise_const = 'CHINARE-38'; s.nominal_years = [2021 2022];
s.vars = [abs_map('NO3',NUT.NO3,NUTX.NO3,'umol/L','standard','direct','') ...
          abs_map('NO2',NUT.NO2,NUTX.NO2,'umol/L','standard','direct','') ...
          abs_map('NH4',NUT.NH4,NUTX.NH4,'umol/L','standard','direct','') ...
          abs_map('PO4',NUT.PO4,NUTX.PO4,'umol/L','standard','direct','') ...
          abs_map('SiO2',NUT.SiO2,NUTX.SiO2,'umol/L','standard','direct','')];
C{end+1} = s;

s = abs_src_template();
s.id = 'SOCCOM'; s.label = 'SOCCOM / GO-BGC floats (ABS subset)';
s.file = '02_macronutrients/SOCCOM_GO-BGC/soccom_gobgc_ABS_nitrate.csv';
s.lat = '^latitude$'; s.lon = '^longitude$'; s.depth = '^(depth|pres|pressure)';
s.time_cols = {'^(time|date|juld)'}; s.station = '^(platformnumber|wmo|floatid|cycle)';
s.vars = abs_map('NO3','^nitrate','(qc|flag)','umol/kg','verified','direct','float era (2014+)');
s.note = 'Catalogue: no BGC-Argo samples in the ABS subset (expect zero rows).';
C{end+1} = s;

s = abs_src_template();
s.id = 'Sherrell2015'; s.label = 'ASPIRE dFe subset (BCO-DMO 765081)';
s.file = '03_iron/Sherrell2015_traceMetals/combined.csv';
s.lat = '^lats?$'; s.lon = '^lons?$'; s.depth = '^(depths?|depthm|press?|pressure)';
s.time_cols = {'^(localdate|dates?|datetime|isotime|time)'}; s.station = '^(stations?|stn|event)';
s.cruise_const = 'NBP10-05 (ASPIRE)'; s.nominal_years = [2010 2011];
s.vars = [abs_map('FeT','^dissfe$','',CFG.SHERRELL_FE_UNIT,'config','direct','72 of 168 rows measured') ...
          abs_map('ChlTot','^chla$','','ug/L','standard','direct','standard BCO-DMO unit assumed') ...
          abs_map('DIN','^totaldin$','','umol/L','standard','direct','COMBINED N: derived DIN only')];
s.note = 'README: nmol/kg; old poster assumed nmol/L (2.7% apart).';
C{end+1} = s;

s = abs_src_template();
s.id = 'Chinni2026'; s.label = 'Chinni et al. 2026 ARTEMIS/ASPIRE Fe';
s.file = '03_iron/Chinni2026_ARTEMIS_ASPIRE/Geochemical_data.xlsx'; s.kind = 'xlsx2row';
s.xlsx_names = {'Cruise','Date','Station','SampleNum','Latitude','Longitude','Depth','dissolvedFe','LabilepFe', ...
                'TotalpFe','d56Fe','d56Fe_error','Fmet','FGMW','d18O'};
s.lat = '^latitude$'; s.lon = '^longitude$'; s.depth = '^depth$'; s.time_cols = {'^date$'};
s.cruise = '^cruise$'; s.station = '^station$';
s.vars = [abs_map('FeT','^dissolvedfe$','','nmol/kg','standard','direct','unit from header row 2') ...
          abs_map('POFe','^totalpfe$','','','unverified','proxy','total particulate Fe incl. lithogenic') ...
          abs_map('POFe','^labilepfe$','','','unverified','proxy','labile particulate Fe')];
C{end+1} = s;

s = abs_src_template();
s.id = 'Gerringa2012'; s.label = 'Gerringa/Alderkamp 2012 PANGAEA tables (no coordinates)';
s.file = '03_iron/Gerringa2012_Alderkamp2012'; s.kind = 'nocoords'; s.nominal_years = 2009;
s.vars = [abs_map('FeT','','','','unverified','nocoords','categorical Area only, Jan-Feb 2009') ...
          abs_map('ChlTot','','','','unverified','nocoords','categorical Area only')];
C{end+1} = s;

s = abs_src_template();
s.id = 'GLODAPv2clim'; s.label = 'GLODAPv2 mapped climatologies';
s.file = '05_GLODAPv2_mapped_climatologies'; s.kind = 'climatology';
s.note = 'Gridded climatology product: not used (only measured samples are compared).';
C{end+1} = s;

SRC = [C{:}];
end

function s = abs_src_template()
s = struct('id','','label','','file','','kind','csv','eml','','lat','','lon','','depth','','time_mode','datecol', ...
    'time_cols',{{}},'cruise','','station','','cast','','sigma0','','qc_style','none','cruise_const','', ...
    'nominal_years',[],'xlsx_names',{{}},'vars',abs_map('','','','','','',''),'note','','dup_files',{{}}, ...
    'depth_const',NaN,'jday_year',NaN,'station_round',0);
s.vars = s.vars([]);
end

function m = abs_map(var, inc, exc, unit, ustat, role, note)
m = struct('var',var,'inc',inc,'exc',exc,'unit',unit,'unit_status',ustat,'role',role,'note',note);
end

% ------------------------------------------------------------------------
% Source loading (generic, header-driven)
% ------------------------------------------------------------------------
function O = abs_load_source(CFG, s)
O = struct();
O.id = s.id; O.ok = false; O.msg = ''; O.n = 0; O.header = {}; O.cols = struct();
O.lon = []; O.lat = []; O.depth = []; O.time = NaT(0,1); O.cruise = strings(0,1); O.station = strings(0,1);
O.bottle = strings(0,1); O.sigma0 = []; O.depth_note = ''; O.flagcols = {}; O.file = '';
O.vars = struct('var',{},'col',{},'found',{},'all_hits',{},'raw',{},'qcpass',{},'unit_raw',{},'unit_canon',{},'unit_status',{},'role',{},'note',{});
if ~any(strcmp(s.kind, {'csv','xlsx2row'})), O.msg = ['not row-level loadable (' s.kind ')']; return; end
fpath = fullfile(CFG.OBS_ROOT, s.file);
if contains(s.file, '*')
    L = dir(fpath);
    L = L(~[L.isdir] & ~startsWith({L.name}, '._') & ~startsWith({L.name}, 'data_summary'));
    if isempty(L), O.msg = ['no file matches ' fpath]; return; end
    [~, ib] = max([L.bytes]); fpath = fullfile(L(ib).folder, L(ib).name);
end
O.file = fpath;
if ~isfile(fpath), O.msg = ['file not found: ' fpath]; return; end
try
    if strcmp(s.kind, 'csv')
        T = readtable(fpath, 'VariableNamingRule','preserve', 'TextType','string');
        hdr = T.Properties.VariableNames;
        uh = cell(size(hdr));
        for c = 1:numel(hdr)
            tk = regexp(hdr{c}, '[\(\[]\s*([^\)\]]+?)\s*[\)\]]', 'tokens', 'once');
            if isempty(tk), tk = regexp(hdr{c}, '(?i)_(uM|nM|umol_?kg|umol_?L|nmol_?kg|nmol_?L|ug_?L|mg_?m3|mL_?L)$', 'tokens', 'once'); end
            if ~isempty(tk), uh{c} = tk{1}; else, uh{c} = ''; end
        end
    else
        T  = readtable(fpath, 'Sheet', 1, 'Range', 'A3', 'ReadVariableNames', false, 'TextType', 'string');
        Cc = readcell(fpath, 'Sheet', 1);
        nc = width(T);
        if numel(s.xlsx_names) == nc
            hdr = s.xlsx_names;
        else
            hdr = cellfun(@abs_cellstr, Cc(1,1:nc), 'UniformOutput', false);
            hdr = matlab.lang.makeUniqueStrings(matlab.lang.makeValidName(hdr));
            O.msg = sprintf('xlsx column count %d differs from verified header (%d); auto names used. ', nc, numel(s.xlsx_names));
        end
        T.Properties.VariableNames = hdr;
        uh = cellfun(@abs_cellstr, Cc(2,1:nc), 'UniformOutput', false);
    end
catch ME
    O.msg = ['read failed: ' ME.message]; return
end
n  = height(T); O.n = n; O.header = hdr;
nn = lower(regexprep(hdr, '[^A-Za-z0-9]', ''));
O.flagcols = hdr(~cellfun('isempty', regexp(nn, '(flag|qc$|qual)', 'once')));
emlU = abs_eml_units(fullfile(CFG.OBS_ROOT, s.eml), ~isempty(s.eml));
cl = abs_resolve(nn, s.lat, ''); cn = abs_resolve(nn, s.lon, ''); cd = abs_resolve(nn, s.depth, '');
O.cols.lat = abs_colname(hdr, cl); O.cols.lon = abs_colname(hdr, cn); O.cols.depth = abs_colname(hdr, cd);
if cl > 0, O.lat = abs_num(T{:,cl}); else, O.lat = nan(n,1); end
if cn > 0, O.lon = abs_num(T{:,cn}); else, O.lon = nan(n,1); end
O.lon(O.lon > 180) = O.lon(O.lon > 180) - 360;
if cd > 0
    O.depth = abs_num(T{:,cd});
    if startsWith(nn{cd}, 'pres'), O.depth_note = 'depth taken as pressure (dbar ~ m, ~1% error)'; end
elseif isfinite(s.depth_const)
    O.depth = s.depth_const * ones(n,1); O.depth_note = sprintf('constant sample depth %g m (no depth column)', s.depth_const);
else
    O.depth = nan(n,1);
end
O.depth(O.depth <= CFG.MISSING_SENTINEL) = NaN;
[O.time, O.cols.time] = abs_parse_time(T, nn, hdr, s);
cc = abs_resolve(nn, s.cruise, ''); O.cols.cruise = abs_colname(hdr, cc);
if cc > 0, O.cruise = abs_numstr(T{:,cc});
elseif ~isempty(s.cruise_const), O.cruise = repmat(string(s.cruise_const), n, 1);
else
    yy = O.time.Year; O.cruise = string(s.id) + "-" + string(yy); O.cruise(isnan(yy)) = string(s.id) + "-unknown";
end
cs = abs_resolve(nn, s.station, ''); ck = abs_resolve(nn, s.cast, '');
if cs > 0
    st = abs_numstr(T{:,cs});
    if ck > 0, st = st + "/" + abs_numstr(T{:,ck}); end
    O.station = string(s.id) + "|" + O.cruise + "|" + st;
else
    dd = string(O.time, 'yyyy-MM-dd'); dd(ismissing(dd)) = "NaT";
    la = O.lat; lo = O.lon;
    if s.station_round > 0, la = round(la/s.station_round)*s.station_round; lo = round(lo/s.station_round)*s.station_round; end
    O.station = string(s.id) + "|" + compose('%.3f', la) + "|" + compose('%.3f', lo) + "|" + dd;
end
O.bottle = string(s.id) + "|" + string((1:n)');
cg = abs_resolve(nn, s.sigma0, '');
if cg > 0, O.sigma0 = abs_num(T{:,cg}); end
base_exc = '(flag|qc$|qual|err|std|stdev|sd$|uncert|method|comment|note|detect|dl$)';
for m = 1:numel(s.vars)
    mp = s.vars(m);
    V = struct('var',mp.var,'col','','found',false,'all_hits',{{}},'raw',nan(n,1),'qcpass',false(n,1), ...
        'unit_raw','','unit_canon','','unit_status','unverified','role',mp.role,'note',mp.note);
    exc = base_exc; if ~isempty(mp.exc), exc = [base_exc '|' mp.exc]; end
    [c, hits] = abs_resolve(nn, mp.inc, exc);
    V.all_hits = hdr(hits);
    if c > 0
        rawh = cell(1, numel(hits)); nh = zeros(1, numel(hits));
        for h = 1:numel(hits)
            x = abs_num(T{:,hits(h)}); x(x <= CFG.MISSING_SENTINEL) = NaN;
            rawh{h} = x; nh(h) = sum(isfinite(x));
        end
        [~, ord] = sort(-nh);                 % most-populated candidate first (stable)
        hits = hits(ord); rawh = rawh(ord); nh = nh(ord); c = hits(1);
        V.found = true; V.col = hdr{c}; raw = rawh{1};
        [V.unit_raw, V.unit_status] = abs_unit_for(CFG, s, mp, c, nn, uh, emlU);
        V.unit_canon = abs_norm_unit(V.unit_raw, mp.var);
        if isempty(V.unit_canon) && ~isempty(mp.unit)
            V.unit_raw = mp.unit; V.unit_status = mp.unit_status; V.unit_canon = abs_norm_unit(mp.unit, mp.var);
        end
        for h = 2:numel(hits)
            if nh(h) == 0 || isempty(V.unit_canon), continue; end
            u2 = abs_unit_for(CFG, s, mp, hits(h), nn, uh, emlU);
            if ~strcmp(abs_norm_unit(u2, mp.var), V.unit_canon), continue; end
            fill = ~isfinite(raw) & isfinite(rawh{h});
            if any(fill), raw(fill) = rawh{h}(fill); V.col = sprintf('%s+%s', V.col, hdr{hits(h)}); end
        end
        V.raw = raw;
        qp = true(n,1);
        if strcmp(s.qc_style, 'glodap')
            fc = find(strcmp(nn, [nn{c} 'f']), 1);
            if ~isempty(fc), qp = qp & ismember(abs_num(T{:,fc}), CFG.GLODAP_ACCEPT_FLAGS); end
            qc = find(strcmp(nn, [nn{c} 'qc']), 1);
            if ~isempty(qc) && CFG.GLODAP_REQUIRE_QC1, qp = qp & (abs_num(T{:,qc}) == 1); end
        end
        V.qcpass = qp;
        if any(strcmp(mp.var, {'THETA','SALT'})) && isempty(V.unit_canon)
            if strcmp(mp.var,'THETA'), V.unit_canon = 'degC'; else, V.unit_canon = 'psu'; end
            V.unit_status = 'assumed';
        end
    end
    O.vars(end+1) = V;
end
O.ok = true;
end

function [u, st] = abs_unit_for(CFG, s, mp, c, nn, uh, emlU)
% Unit priority: user override > documented source unit > header text > EML > mapping default.
key = [s.id '__' mp.var];
if isfield(CFG.UNIT_OVERRIDES, key), u = CFG.UNIT_OVERRIDES.(key); st = 'user_override';
elseif ~isempty(mp.unit) && any(strcmp(mp.unit_status, {'verified','config'})), u = mp.unit; st = mp.unit_status;
elseif ~isempty(uh{c}), u = uh{c}; st = 'from_header';
elseif isKey(emlU, nn{c}), u = emlU(nn{c}); st = 'from_eml';
else, u = mp.unit; st = mp.unit_status;
end
end

function name = abs_colname(hdr, c)
if c > 0, name = hdr{c}; else, name = '(none)'; end
end

function [c, hits] = abs_resolve(nn, inc, exc)
c = 0; hits = [];
if isempty(inc), return; end
hit = ~cellfun('isempty', regexp(nn, inc, 'once'));
if ~isempty(exc), hit = hit & cellfun('isempty', regexp(nn, exc, 'once')); end
hits = find(hit);
if ~isempty(hits), c = hits(1); end
end

function x = abs_num(col)
if isnumeric(col) || islogical(col), x = double(col);
elseif isdatetime(col) || isduration(col), x = nan(size(col));
else, x = str2double(string(col)); end
x = x(:);
end

function s = abs_numstr(col)
if isnumeric(col), s = string(col); s(isnan(col)) = "";
else, s = string(col); s(ismissing(s)) = ""; end
s = strtrim(s(:));
end

function s = abs_cellstr(c)
if ischar(c), s = c;
elseif isstring(c) && ~ismissing(c), s = char(c);
elseif isnumeric(c) && ~isempty(c) && isfinite(c), s = num2str(c);
else, s = ''; end
end

function [t, colname] = abs_parse_time(T, nn, hdr, s)
n = height(T); t = NaT(n,1); colname = '(none)';
if strcmp(s.time_mode, 'ymdhm')
    c = zeros(1, numel(s.time_cols));
    for k = 1:numel(s.time_cols), c(k) = abs_resolve(nn, s.time_cols{k}, ''); end
    if any(c(1:3) == 0), return; end
    y = abs_num(T{:,c(1)}); mo = abs_num(T{:,c(2)}); d = abs_num(T{:,c(3)});
    h = 12*ones(n,1); mi = zeros(n,1);
    if numel(c) >= 4 && c(4) > 0, hh = abs_num(T{:,c(4)}); ok = hh >= 0 & hh < 24; h(ok) = hh(ok); end
    if numel(c) >= 5 && c(5) > 0, mm = abs_num(T{:,c(5)}); ok = mm >= 0 & mm < 60; mi(ok) = mm(ok); end
    bad = ~(y > 1900 & mo >= 1 & mo <= 12 & d >= 1 & d <= 31);
    y(bad) = NaN;
    t = datetime(y, mo, d, h, mi, 0);
    colname = strjoin(hdr(c(c > 0)), '/');
elseif strcmp(s.time_mode, 'jday')
    c = abs_resolve(nn, s.time_cols{1}, '');
    if c == 0 || ~isfinite(s.jday_year), return; end
    jd = abs_num(T{:,c});
    t = datetime(s.jday_year, 1, 1) + days(jd - 1);
    colname = sprintf('%s (day 1 = 1 Jan %d)', hdr{c}, s.jday_year);
else
    for k = 1:numel(s.time_cols)
        c = abs_resolve(nn, s.time_cols{k}, '');
        if c > 0, t = abs_to_datetime(T{:,c}); colname = hdr{c}; return; end
    end
end
end

function t = abs_to_datetime(x)
if isdatetime(x), t = x(:); if ~isempty(t.TimeZone), t.TimeZone = ''; end; return; end
if isnumeric(x)
    x = double(x(:)); t = NaT(numel(x),1);
    ymd = x >= 19000101 & x <= 21001231 & x == round(x);
    if any(ymd), t(ymd) = datetime(floor(x(ymd)/1e4), floor(mod(x(ymd),1e4)/100), mod(x(ymd),100)); end
    dn = ~ymd & x > 6e5 & x < 8e5;
    if any(dn), t(dn) = datetime(x(dn), 'ConvertFrom', 'datenum'); end
    ex = ~ymd & ~dn & x > 2e4 & x < 8e4;
    if any(ex), t(ex) = datetime(x(ex), 'ConvertFrom', 'excel'); end
    return
end
str = string(x(:)); str(ismissing(str)) = "";
fmts = {'yyyy-MM-dd''T''HH:mm:ss''Z''','yyyy-MM-dd''T''HH:mm:ss','yyyy-MM-dd''T''HH:mm','yyyy-MM-dd HH:mm:ss', ...
        'yyyy-MM-dd HH:mm','yyyy-MM-dd','yyyy/MM/dd HH:mm','yyyy/MM/dd','MM/dd/yyyy HH:mm:ss','MM/dd/yyyy HH:mm', ...
        'MM/dd/yyyy','M/d/yyyy H:mm','M/d/yyyy','dd-MMM-yyyy HH:mm:ss','dd-MMM-yyyy','yyyyMMdd'};
t = NaT(numel(str),1); best = 0;
for k = 1:numel(fmts)
    try
        tt = datetime(str, 'InputFormat', fmts{k});
        nk = sum(~isnat(tt));
        if nk > best, t = tt(:); best = nk; end
    catch
    end
end
end

function U = abs_eml_units(f, use)
U = containers.Map('KeyType','char','ValueType','char');
if ~use || ~isfile(f), return; end
txt = fileread(f);
blocks = regexp(txt, '<attribute[\s>].*?</attribute>', 'match');
for b = 1:numel(blocks)
    nm = regexp(blocks{b}, '<attributeName>\s*(.*?)\s*</attributeName>', 'tokens', 'once');
    un = regexp(blocks{b}, '<(standardUnit|customUnit)>\s*(.*?)\s*</(standardUnit|customUnit)>', 'tokens', 'once');
    if ~isempty(nm) && ~isempty(un), U(lower(regexprep(nm{1}, '[^A-Za-z0-9]', ''))) = un{2}; end
end
end

% ------------------------------------------------------------------------
% Units
% ------------------------------------------------------------------------
function cu = abs_norm_unit(u, var)
cu = '';
s = lower(char(u)); s = strrep(s, char(181), 'u'); s = strrep(s, char(956), 'u');
s = regexprep(s, '\s+', ''); s = strrep(s, '^', ''); s = strrep(s, '-', '');
s = regexprep(s, '[\(\)\[\]]', '');
s = regexprep(s, '(kg|l)1$', '$1'); s = regexprep(s, '(kg|l)1/', '$1/');
if isempty(s)
    if strcmp(var, 'SALT'), cu = 'psu'; end
    return
end
if contains(s, {'celsius','degc'}) || any(strcmp(s, {'c','degreesc','its90','degcits90'})), cu = 'degC'; return; end
if strcmp(var, 'SALT') && (contains(s, {'psu','pss','practical','dimensionless','unitless'})), cu = 'psu'; return; end
if contains(s, {'ml/l','mll','milliliterperliter','millilitersperliter'}), cu = 'mL/L'; return; end
kg = contains(s, {'kg','kilogram'});
m3 = contains(s, {'m3','cubicmeter','cubicmetre','metercubed','metrecubed','meterscubed'});
L  = contains(s, {'/l','perl','liter','litre'}) || endsWith(s, 'l') || any(strcmp(s, {'um','nm','micromolar','nanomolar'}));
if startsWith(s, {'mmol','millimol'}) && m3, cu = 'mmol/m3'; return; end
if startsWith(s, {'meq','milliequiv'}) && m3, cu = 'meq/m3'; return; end
if startsWith(s, {'nmol','nanomol'}) || any(strcmp(s, {'nm','nanomolar'}))
    if kg, cu = 'nmol/kg'; elseif L, cu = 'nmol/L'; end; return
end
if startsWith(s, {'umol','micromol','ueq','microequiv'}) || any(strcmp(s, {'um','micromolar'}))
    eq = contains(s, {'eq','equiv'});
    if kg, if eq, cu = 'ueq/kg'; else, cu = 'umol/kg'; end
    elseif L, if eq, cu = 'ueq/L'; else, cu = 'umol/L'; end
    end
    return
end
if startsWith(s, {'ug','microgram'})
    if kg, cu = 'ug/kg'; elseif L, cu = 'ug/L'; end; return
end
if startsWith(s, {'mg','milligram'}) && m3, cu = 'mg/m3'; return; end
end

function [v, ok, how] = abs_convert(raw, cu, mu, rho, mass, var)
v = nan(size(raw)); ok = true; how = '';
switch mu
    case {'degC','psu'}
        if any(strcmp(cu, {'degC','psu'})), v = raw; how = 'identity'; else, ok = false; end
    case {'mmol/m3','meq/m3'}
        switch cu
            case {'umol/L','ueq/L','mmol/m3','meq/m3'}, v = raw; how = 'x1 (umol/L = mmol/m3)';
            case {'umol/kg','ueq/kg'}, v = raw .* rho / 1000; how = 'x rho/1000';
            case 'nmol/L', v = raw * 1e-3; how = 'x 1e-3';
            case 'nmol/kg', v = raw .* rho / 1e6; how = 'x rho/1e6';
            case 'mL/L'
                if strcmp(var, 'O2'), v = raw * 44.6596; how = 'x 44.6596 (O2 mL/L -> umol/L)'; else, ok = false; end
            case {'ug/L','mg/m3'}
                if mass > 0, v = raw / mass; how = sprintf('/ %.3f (mass -> mol)', mass); else, ok = false; end
            case 'ug/kg'
                if mass > 0, v = raw .* rho / 1000 / mass; how = sprintf('x rho/1000 / %.3f', mass); else, ok = false; end
            otherwise, ok = false;
        end
    case 'mg/m3'
        switch cu
            case {'mg/m3','ug/L'}, v = raw; how = 'x1 (ug/L = mg/m3)';
            case 'ug/kg', v = raw .* rho / 1000; how = 'x rho/1000';
            otherwise, ok = false;
        end
    otherwise
        ok = false;
end
end

function rho = abs_rho(CFG, MODEL, O)
n = O.n;
switch lower(CFG.DENSITY_POLICY)
    case 'rhoconst', rho = MODEL.rhoConst * ones(n,1);
    case 'sigma0'
        rho = MODEL.rhoConst * ones(n,1);
        if ~isempty(O.sigma0), g = isfinite(O.sigma0) & O.sigma0 > 15 & O.sigma0 < 35; rho(g) = 1000 + O.sigma0(g); end
    case 'constant', rho = CFG.RHO_CONSTANT * ones(n,1);
    otherwise, error('ABS:rho', 'Unknown DENSITY_POLICY "%s"', CFG.DENSITY_POLICY);
end
end

% ------------------------------------------------------------------------
% Matching (observation -> summer-mean model profile)
% ------------------------------------------------------------------------
function mi = abs_mapinfo(var, src, role)
mi = struct('var',var,'source',src,'role',role,'found',false,'col','','unit_raw','','unit_canon','', ...
    'unit_status','','unit_ok',false,'conversion','','n_valid',0,'yr',[NaN NaN],'n_used',0,'n_matched',0,'note','');
end

function abs_led(LED, key, reason, n)
if n <= 0 && ~strcmp(reason, 'source_not_loaded'), return; end
if isKey(LED, key), c = LED(key); else, c = struct(); end
if isfield(c, reason), c.(reason) = c.(reason) + n; else, c.(reason) = n; end
LED(key) = c;
end

function u = abs_obs_used(O, ok, CFG)
tv = ~isnat(O.time);
mo = nan(O.n,1); yr = nan(O.n,1);
mo(tv) = O.time(tv).Month; yr(tv) = O.time(tv).Year;
u = ok & tv & ismember(mo, CFG.SUMMER_MONTHS) & yr >= CFG.OBS_YEARS(1) & yr <= CFG.OBS_YEARS(2);
end

function [M, COV, LED, MAPINFO, PROF] = abs_match_all(CFG, REG, SEL, SRC, OBS, G, W, MODEL)
LED  = containers.Map('KeyType','char','ValueType','any');
PROF = containers.Map('KeyType','char','ValueType','any');
PC   = containers.Map('KeyType','char','ValueType','any');
CMC  = containers.Map('KeyType','char','ValueType','any');
STC  = containers.Map('KeyType','char','ValueType','any');
GEO  = containers.Map('KeyType','char','ValueType','any');
MAPINFO = abs_mapinfo('','',''); MAPINFO = MAPINFO([]);
Mc = {}; Cc = {};
SW = find([W.summer]);
bb = [min(G.lon(:)) max(G.lon(:)) min(G.lat(:)) max(G.lat(:))];
okUnits = {'verified','from_header','from_eml','user_override','config','assumed'};
if CFG.ACCEPT_STANDARD_UNITS, okUnits{end+1} = 'standard'; end
fprintf('\n[match] %d variable(s) x %d source(s); model summer windows: %d\n', numel(SEL), numel(SRC), numel(SW));
for a = 1:numel(SEL)
    R = REG(SEL(a));
    for s = 1:numel(SRC)
        if isempty(SRC(s).vars), continue; end
        for m = find(strcmp({SRC(s).vars.var}, R.name))
            mp  = SRC(s).vars(m); key = [R.name '|' SRC(s).id];
            mi  = abs_mapinfo(R.name, SRC(s).id, mp.role); mi.note = mp.note;
            O   = OBS{s};
            if ~O.ok
                abs_led(LED, key, 'source_not_loaded', 0); mi.note = strtrim([mi.note ' | ' O.msg]);
                MAPINFO(end+1) = mi; continue %#ok<AGROW>
            end
            V = O.vars(m);
            mi.found = V.found; mi.col = V.col; mi.unit_raw = V.unit_raw; mi.unit_canon = V.unit_canon; mi.unit_status = V.unit_status;
            n = O.n; abs_led(LED, key, 'raw_rows', n);
            if ~V.found, abs_led(LED, key, 'column_not_found', n); MAPINFO(end+1) = mi; continue; end %#ok<AGROW>
            valid = isfinite(V.raw);
            abs_led(LED, key, 'missing_value', sum(~valid));
            ok = valid & V.qcpass;
            abs_led(LED, key, 'qc_rejected', sum(valid & ~V.qcpass));
            used = abs_obs_used(O, ok, CFG);
            mi.n_valid = sum(ok); mi.n_used = sum(used);
            if any(used), yy = O.time(used).Year; mi.yr = [min(yy) max(yy)]; end
            inbox = used & O.lon >= bb(1) & O.lon <= bb(2) & O.lat >= bb(3) & O.lat <= bb(4);
            matched = false(n,1);
            mi.unit_ok = ~isempty(V.unit_canon) && (any(strcmp(V.unit_status, okUnits)) || CFG.ALLOW_UNVERIFIED_UNITS);
            if ~strcmp(mp.role, 'direct')
                abs_led(LED, key, 'proxy_not_used', sum(ok));
            elseif ~mi.unit_ok
                abs_led(LED, key, 'unit_unverified', sum(ok));
            elseif isempty(SW)
                abs_led(LED, key, 'no_summer_model_windows', sum(ok));
            else
                rho = abs_rho(CFG, MODEL, O);
                [val, okc, how] = abs_convert(V.raw, V.unit_canon, R.units, rho, R.mass, R.name);
                if strcmp(R.name, 'DIC') && CFG.DIC_TREND_PER_YR ~= 0
                    yrs = nan(n,1); tv = ~isnat(O.time); yrs(tv) = O.time(tv).Year + (day(O.time(tv),'dayofyear')-1)/365.25;
                    val = val - CFG.DIC_TREND_PER_YR * (yrs - CFG.DIC_REF_YEAR);
                    how = sprintf('%s; DIC trend %.2f/yr removed to %d', how, CFG.DIC_TREND_PER_YR, CFG.DIC_REF_YEAR);
                end
                mi.conversion = how;
                if ~okc
                    abs_led(LED, key, 'unit_unconvertible', sum(ok));
                else
                    [Mt, matched] = abs_match_mapping(CFG, R, SRC(s), O, val, V.unit_status, ok, bb, G, W, SW, key, LED, PC, CMC, STC, GEO, PROF);
                    if ~isempty(Mt), Mc{end+1} = Mt; end %#ok<AGROW>
                end
            end
            mi.n_matched = sum(matched);
            abs_led(LED, key, 'matched', sum(matched));
            if strcmp(mp.role, 'direct') && any(inbox)
                k = find(inbox);
                Cc{end+1} = table(repmat(string(R.name), numel(k), 1), repmat(string(SRC(s).id), numel(k), 1), ...
                    O.lon(k), O.lat(k), O.depth(k), O.time(k), matched(k), O.station(k), O.bottle(k), ...
                    'VariableNames', {'var','source','lon','lat','depth','time','matched','station','bottle'}); %#ok<AGROW>
            end
            MAPINFO(end+1) = mi; %#ok<AGROW>
        end
    end
end
if isempty(Mc), M = abs_empty_M(); else, M = vertcat(Mc{:}); end
if isempty(Cc)
    COV = table(strings(0,1), strings(0,1), zeros(0,1), zeros(0,1), zeros(0,1), NaT(0,1), false(0,1), ...
        strings(0,1), strings(0,1), 'VariableNames', {'var','source','lon','lat','depth','time','matched','station','bottle'});
else
    COV = vertcat(Cc{:});
end
end

function M = abs_empty_M()
z = zeros(0,1); s = strings(0,1);
M = table(s, s, z, z, z, z, z, z, NaT(0,1), z, z, z, z, z, s, s, s, s, s, 'VariableNames', ...
    {'var','source','obs','mod','bias','lon','lat','depth','time','nwin','i','j','dist_km','colH','station','cruise','bottle','placement','unit_status'});
end

function [Mt, matched] = abs_match_mapping(CFG, R, s, O, val, ustat, ok, bb, G, W, SW, key, LED, PC, CMC, STC, GEO, PROF)
n = O.n; matched = false(n,1); Mt = [];
tv = ~isnat(O.time);
c = ok;
abs_led(LED, key, 'no_valid_time', sum(c & ~tv)); c = c & tv;
mo = nan(n,1); yr = nan(n,1); mo(tv) = O.time(tv).Month; yr(tv) = O.time(tv).Year;
r = c & ~ismember(mo, CFG.SUMMER_MONTHS); abs_led(LED, key, 'outside_summer_months', sum(r)); c = c & ~r;
r = c & ~(yr >= CFG.OBS_YEARS(1) & yr <= CFG.OBS_YEARS(2)); abs_led(LED, key, 'outside_obs_years', sum(r)); c = c & ~r;
r = c & (~isfinite(O.lon) | ~isfinite(O.lat) | ~isfinite(O.depth) | O.depth < -1);
abs_led(LED, key, 'no_position_or_depth', sum(r)); c = c & ~r;
if ~isempty(CFG.EXCLUDE_BOXES)
    r = false(n,1);
    for b = 1:size(CFG.EXCLUDE_BOXES,1)
        B = CFG.EXCLUDE_BOXES(b,:); r = r | (O.lon >= B(1) & O.lon <= B(2) & O.lat >= B(3) & O.lat <= B(4));
    end
    r = r & c; abs_led(LED, key, 'excluded_box', sum(r)); c = c & ~r;
end
r = c & ~(O.lon >= bb(1) & O.lon <= bb(2) & O.lat >= bb(3) & O.lat <= bb(4));
abs_led(LED, key, 'outside_domain', sum(r)); c = c & ~r;
idx = find(c);
if isempty(idx), return; end
nq = numel(idx); ii = zeros(nq,1); jj = ii; dk = nan(nq,1); good = false(nq,1);
for q = 1:nq
    k = idx(q); sk = sprintf('%.4f|%.4f', O.lon(k), O.lat(k));
    if isKey(STC, sk), rs = STC(sk); else, rs = abs_map_station(O.lon(k), O.lat(k), G, CFG); STC(sk) = rs; end
    if strcmp(rs.status, 'ok')
        ii(q) = rs.i; jj(q) = rs.j; dk(q) = rs.dist; good(q) = true;
        if rs.dry_station_cell, abs_led(LED, key, 'info_station_cell_dry_reassigned', 1); end
    else
        abs_led(LED, key, rs.status, 1);
    end
end
idx = idx(good); ii = ii(good); jj = jj(good); dk = dk(good);
if isempty(idx), return; end
abs_column_means(CMC, PC, W, SW, R, unique([ii jj], 'rows'), CFG);
nq = numel(idx); mv = nan(nq,1); nwin = zeros(nq,1); pcode = strings(nq,1); colH = nan(nq,1);
for q = 1:nq
    cm = CMC(sprintf('%s|%d|%d', R.name, ii(q), jj(q)));
    nwin(q) = cm.nwin;
    if cm.nwin < CFG.MIN_SUMMER_WINDOWS, pcode(q) = "too_few_summer_windows"; continue; end
    gk = sprintf('%d|%d', ii(q), jj(q));
    if isKey(GEO, gk), g = GEO(gk); else, g = abs_col_geom(G, ii(q), jj(q)); GEO(gk) = g; end
    [mv(q), cde] = abs_place(cm.prof, g, max(O.depth(idx(q)), 0), CFG);
    pcode(q) = string(cde); colH(q) = g.zbot;
    if isfinite(mv(q))
        pk = sprintf('%s|%d|%d', R.name, ii(q), jj(q));
        if ~isKey(PROF, pk), PROF(pk) = struct('z', g.zc(g.kt:g.kb), 'v', cm.prof(g.kt:g.kb)); end
    end
end
miss = ~isfinite(mv);
for u = unique(pcode(miss))', abs_led(LED, key, char(u), sum(pcode == u & miss)); end
abs_led(LED, key, 'info_surface_top_cell', sum(pcode == "top_cell"));
abs_led(LED, key, 'info_bottom_cell', sum(pcode == "bottom_cell"));
hit = ~miss;
if ~any(hit), return; end
k = idx(hit); matched(k) = true; nk = numel(k);
Mt = table(repmat(string(R.name), nk, 1), repmat(string(s.id), nk, 1), val(k), mv(hit), mv(hit) - val(k), ...
    O.lon(k), O.lat(k), max(O.depth(k), 0), O.time(k), nwin(hit), ii(hit), jj(hit), dk(hit), colH(hit), ...
    O.station(k), O.cruise(k), O.bottle(k), pcode(hit), repmat(string(ustat), nk, 1), 'VariableNames', ...
    {'var','source','obs','mod','bias','lon','lat','depth','time','nwin','i','j','dist_km','colH','station','cruise','bottle','placement','unit_status'});
end

% ------------------------------------------------------------------------
% Support classification + report
% ------------------------------------------------------------------------
function SUP = abs_support(REG, SEL, MAPINFO)
SUP = struct('name',{},'short',{},'text',{},'nmatch',{});
for a = 1:numel(SEL)
    R = REG(SEL(a)); I = MAPINFO(strcmp({MAPINFO.var}, R.name));
    nm = sum([I.n_matched]); dr = strcmp({I.role}, 'direct');
    if isempty(I)
        sh = 'UNSUPPORTED'; tx = ['No matching observations: ' R.note];
    elseif nm > 0
        srcs = unique({I([I.n_matched] > 0).source});
        sh = 'MATCHED'; tx = sprintf('MATCHED: N = %d from %s', nm, strjoin(srcs, ', '));
    elseif ~any(dr)
        sh = 'PROXY ONLY'; tx = ['No matching observations (only proxy or no-coordinate data): ' strjoin(unique({I.note}), '; ')];
    else
        D = I(dr); nu = sum([D.n_used]);
        if nu > 0 && any(~[D.unit_ok] & [D.n_used] > 0)
            sh = 'UNITS UNVERIFIED'; tx = sprintf(['%d summer obs exist but units are unverified -> excluded. ' ...
                'Check SECTION 2, then set CFG.UNIT_OVERRIDES.<Source>__%s.'], nu, R.name);
        elseif nu > 0
            sh = 'NO MATCH'; tx = sprintf('%d summer obs exist but none matched (distance/depth/windows: see ledger).', nu);
        elseif any([D.n_valid] > 0)
            sh = 'NO SUMMER OBS'; tx = 'Valid observations exist, but none in the summer months / OBS_YEARS.';
        else
            sh = 'NO VALID OBS'; tx = 'Mapped columns hold no valid values after QC (or the file is missing).';
        end
    end
    SUP(end+1) = struct('name',R.name,'short',sh,'text',tx,'nmatch',nm); %#ok<AGROW>
end
end

function abs_print_report(MAPINFO, LED, SUP, W)
fprintf('\n[mapping table]  (used = valid, summer months, OBS_YEARS)\n%-7s %-14s %-9s %-16s %-10s %-13s %7s %7s %10s %7s  %s\n', ...
    'var','source','role','column','unit','unit status','valid','used','years','match','conversion');
for k = 1:numel(MAPINFO)
    I = MAPINFO(k); ys = '-';
    if all(isfinite(I.yr)), ys = sprintf('%d-%d', I.yr(1), I.yr(2)); end
    col = I.col; if ~I.found, col = '(not found)'; end
    fprintf('%-7s %-14s %-9s %-16s %-10s %-13s %7d %7d %10s %7d  %s\n', I.var, I.source, I.role, abs_trunc(col,16), ...
        abs_trunc(I.unit_canon,10), I.unit_status, I.n_valid, I.n_used, ys, I.n_matched, I.conversion);
end
fprintf('\n[exclusion ledger] (pipeline order; info_* lines do not exclude)\n');
ks = keys(LED);
order = {'raw_rows','missing_value','qc_rejected','column_not_found','proxy_not_used','unit_unverified','unit_unconvertible', ...
    'no_summer_model_windows','no_valid_time','outside_summer_months','outside_obs_years','no_position_or_depth','excluded_box', ...
    'outside_domain','no_wet_column_within_dist','station_cell_dry','land_or_ice_crossing','too_few_summer_windows', ...
    'above_water_top','below_model_bottom','surface_excluded','bottom_excluded','non_contiguous_column','no_wet_levels', ...
    'model_nan','matched','info_station_cell_dry_reassigned','info_surface_top_cell','info_bottom_cell','source_not_loaded'};
for k = 1:numel(ks)
    c = LED(ks{k}); f = fieldnames(c); parts = {};
    for o = 1:numel(order), if isfield(c, order{o}), parts{end+1} = sprintf('%s=%d', order{o}, c.(order{o})); end, end %#ok<AGROW>
    extra = setdiff(f, order);
    for o = 1:numel(extra), parts{end+1} = sprintf('%s=%d', extra{o}, c.(extra{o})); end %#ok<AGROW>
    fprintf('  %-24s %s\n', ks{k}, strjoin(parts, ' | '));
end
fprintf('\n[support per selected variable]\n');
for a = 1:numel(SUP), fprintf('  %-7s %-16s %s\n', SUP(a).name, SUP(a).short, SUP(a).text); end
ns = sum(~[W.accepted] & ~[W.snapshot]);
if ns > 0, fprintf('  NOTE: %d short averaging window(s) excluded (see [windows]).\n', ns); end
end

function s = abs_trunc(s, n)
s = char(s); if numel(s) > n, s = [s(1:n-1) '~']; end
end

% ------------------------------------------------------------------------
% Figure statistics (all computation for Figures 1-5 lives here)
% ------------------------------------------------------------------------
function S = abs_compute_figstats(S, CFG)
M = S.M; nsel = numel(S.SEL);
if height(M) > 0
    M.region = abs_assign_region(M.lon, M.lat, CFG.REGIONS);
    M.shelf  = M.colH <= CFG.SHELF_DEPTH_M;
else
    M.region = strings(0,1); M.shelf = false(0,1);
end
S.M = M;
edges = CFG.DEPTH_BINS(:)'; zmid = 0.5*(edges(1:end-1) + edges(2:end));
S.F2 = cell(1,nsel); S.F3 = cell(1,nsel); S.F4 = cell(1,nsel);
S.F5 = struct('names',{cell(1,nsel)},'units',{cell(1,nsel)},'N',zeros(1,nsel),'bias',nan(1,nsel), ...
              'sd',nan(1,nsel),'rel',nan(1,nsel),'relsd',nan(1,nsel));
for a = 1:nsel
    R = S.REG(S.SEL(a)); nm = string(R.name); st = S.SUP(a).text;
    k = M.var == nm;
    o = M.obs(k); m = M.mod(k); b = m - o; z = M.depth(k);
    % ---------- Figure 2 ----------
    D = struct('name',R.name,'units',R.units_tex,'status',st,'N',numel(o),'obs',o,'mod',m,'depth',z, ...
        'lim',[0 1],'zlim',[0 1],'stat_text','','sources','','model_only',false,'mvals',[],'mdepth',NaN,'mtext','');
    if D.N > 0
        rr = NaN;
        if D.N >= 3 && std(o) > 0 && std(m) > 0, cc = corrcoef(o, m); rr = cc(1,2); end
        lo = min([o; m]); hi = max([o; m]); pad = 0.05*max(hi - lo, 1e-9*max(1,abs(hi)));
        D.lim  = [lo - pad, hi + pad];
        D.zlim = [0 max(1, max(z))];
        rs = 'n/a'; if isfinite(rr), rs = sprintf('%.2f', rr); end
        yy = M.time(k).Year;
        D.stat_text = sprintf('N = %d (%d stations)\nobs years %d-%d\nbias (M-O) = %.3g\nRMSE = %.3g\nr = %s', ...
            D.N, numel(unique(M.station(k))), min(yy), max(yy), mean(b), sqrt(mean(b.^2)), rs);
        if strcmp(R.name, 'DIC') && CFG.DIC_TREND_PER_YR == 0 && max(yy) - min(yy) > 5
            D.stat_text = sprintf('%s\n(no anthropogenic DIC trend removed)', D.stat_text);
        end
        D.sources = strjoin(cellstr(unique(M.source(k))), ', ');
    elseif isfield(S,'MR') && numel(S.MR) >= a && ~isempty(S.MR{a})
        v = S.MR{a}.vals;
        D.model_only = true; D.mvals = v; D.mdepth = S.MR{a}.depth;
        D.mtext = sprintf(['No matching JFM observations\nmodel JFM mean, %d windows\n' ...
            'min %.3g | median %.3g | max %.3g\n5-95%%: %.3g to %.3g\n%d open-ocean cells'], ...
            S.MR{a}.nwin, min(v), abs_quantile(v,0.5), max(v), abs_quantile(v,0.05), abs_quantile(v,0.95), numel(v));
    end
    S.F2{a} = D;
    % ---------- Figure 3 ----------
    band = CFG.FIG3_DEPTH_BAND;
    kb = k & M.depth >= band(1) & M.depth <= band(2);
    D = struct('name',R.name,'units',R.units_tex,'status',st,'N',sum(kb),'lon',[],'lat',[],'bias',[],'n',[],'clim',[-1 1]);
    if sum(kb) == 0 && sum(k) > 0
        D.status = sprintf('%s | none in %g-%g m band', st, band(1), band(2));
    end
    if D.N > 0
        if strcmpi(CFG.FIG3_AGGREGATE, 'station'), key = M.station(kb); else, key = string((1:sum(kb))'); end
        [~, ~, ic] = unique(key);
        D.lon  = accumarray(ic, M.lon(kb), [], @mean);
        D.lat  = accumarray(ic, M.lat(kb), [], @mean);
        D.bias = accumarray(ic, M.bias(kb), [], @mean);
        D.n    = accumarray(ic, 1);
        q = abs_quantile(abs(D.bias), 0.95); if ~(q > 0), q = max(abs(D.bias)); end; if ~(q > 0), q = 1; end
        D.clim = [-q q];
    end
    S.F3{a} = D;
    % ---------- Figure 4 ----------
    D = struct('name',R.name,'units',R.units_tex,'status',st,'N',sum(k),'zmid',zmid,'edges',edges,'groups',{{}},'maxz',edges(end));
    if D.N > 0
        switch lower(CFG.FIG4_SPLIT)
            case 'region', gl = [string({CFG.REGIONS.name}) "Other"]; gk = M.region(k);
            case 'shelf'
                gl = [sprintf("Shelf (<= %g m)", CFG.SHELF_DEPTH_M), "Off-shelf"];
                gk = repmat(gl(2), sum(k), 1); gk(M.shelf(k)) = gl(1);
            otherwise, gl = "All"; gk = repmat("All", sum(k), 1);
        end
        bi = discretize(z, edges);
        for g = 1:numel(gl)
            sel = gk == gl(g);
            if ~any(sel), continue; end
            Gk = struct('name',char(gl(g)),'n',zeros(1,numel(zmid)),'mu',nan(1,numel(zmid)),'lo',nan(1,numel(zmid)),'hi',nan(1,numel(zmid)));
            for q = 1:numel(zmid)
                x = b(sel & bi == q);
                if isempty(x), continue; end
                Gk.n(q) = numel(x); Gk.mu(q) = mean(x);
                if strcmpi(CFG.FIG4_SPREAD, 'std'), sd = std(x); Gk.lo(q) = Gk.mu(q) - sd; Gk.hi(q) = Gk.mu(q) + sd;
                else, Gk.lo(q) = abs_quantile(x, 0.25); Gk.hi(q) = abs_quantile(x, 0.75); end
            end
            D.groups{end+1} = Gk;
        end
        if ~isempty(D.groups)
            used = find(any(cell2mat(cellfun(@(gg) gg.n(:)', D.groups(:), 'UniformOutput', false)) > 0, 1));
            if ~isempty(used), D.maxz = edges(max(used) + 1); end
        end
    end
    S.F4{a} = D;
    % ---------- Figure 5 ----------
    S.F5.names{a} = R.name; S.F5.units{a} = R.units; S.F5.N(a) = numel(o);
    if ~isempty(o)
        mo = mean(o); S.F5.bias(a) = mean(b); S.F5.sd(a) = std(b);
        if abs(mo) > eps, S.F5.rel(a) = 100*mean(b)/abs(mo); S.F5.relsd(a) = 100*std(b)/abs(mo); end
    end
end
S.F1 = abs_fig1_stats(S, CFG);
S.stat_hash = abs_cfg_hash(CFG, 'stat');
end

function F = abs_fig1_stats(S, CFG)
COV = S.COV; edges = CFG.DEPTH_BINS(:)';
F = struct();
F.season = S.season;
srcs = unique(COV.source, 'stable');
F.src = cell(1, numel(srcs));
for k = 1:numel(srcs)
    C = COV(COV.source == srcs(k), :);
    F.src{k} = abs_station_positions(C);
    F.src{k}.id = char(srcs(k));
    yy = C.time.Year; F.src{k}.years = sprintf('%d-%d', min(yy), max(yy));
end
[~, ia] = unique(COV.bottle);
yb = COV.time(ia).Year;
F.years = unique(yb)';
F.year_bt = arrayfun(@(y) sum(yb == y), F.years);
[~, is] = unique(COV.station);
ys = COV.time(is).Year;
F.year_st = arrayfun(@(y) sum(ys == y), F.years);
F.depth_bt = histcounts(COV.depth(ia), edges);
bn = discretize(COV.depth, edges);
okb = ~isnan(bn); [~, id] = unique(COV.station(okb) + "|" + string(bn(okb)));
bb = bn(okb); F.depth_st = histcounts(bb(id), 0.5:1:(numel(edges)-0.5));
F.depth_labels = arrayfun(@(q) sprintf('%g-%g', edges(q), edges(q+1)), 1:numel(edges)-1, 'UniformOutput', false);
F.var = cell(1, numel(S.SEL));
for a = 1:numel(S.SEL)
    D = abs_station_positions(COV(COV.var == string(S.REG(S.SEL(a)).name), :));
    D.name = S.REG(S.SEL(a)).name; D.status = S.SUP(a).text;
    F.var{a} = D;
end
F.subtitle = sprintf('Observations used: %s months, years %d-%d, inside the model domain | %d stations, %d bottles', ...
    S.season, CFG.OBS_YEARS(1), CFG.OBS_YEARS(2), numel(is), numel(ia));
end

function D = abs_station_positions(C)
D = struct('lon',[],'lat',[]);
if height(C) == 0, return; end
[~, ia] = unique(C.station);
D.lon = C.lon(ia); D.lat = C.lat(ia);
end

function rg = abs_assign_region(lon, lat, REG)
rg = repmat("Other", numel(lon), 1); done = false(numel(lon), 1);
for k = 1:numel(REG)
    in = ~done & lon >= REG(k).lon(1) & lon <= REG(k).lon(2) & lat >= REG(k).lat(1) & lat <= REG(k).lat(2);
    rg(in) = string(REG(k).name); done = done | in;
end
end

function q = abs_quantile(x, p)
x = sort(x(isfinite(x))); n = numel(x);
if n == 0, q = NaN; return; end
if n == 1, q = x; return; end
pos = 1 + (n-1)*p; lo = floor(pos); hi = ceil(pos);
q = x(lo) + (pos - lo)*(x(hi) - x(lo));
end

% ------------------------------------------------------------------------
% Plot helpers
% ------------------------------------------------------------------------
function pages = abs_paginate(n, per)
np = ceil(n/per); pages = cell(1, np);
for p = 1:np, pages{p} = (p-1)*per+1 : min(n, p*per); end
end

function abs_style(ax, P)
set(ax, 'TickDir', P.TICK_DIR, 'LineWidth', P.AXES_LW, 'Box', 'on', 'FontSize', P.FONT_SIZE, ...
    'FontName', P.FONT_NAME, 'Layer', 'top');
end

function cb = abs_colorbar(ax, P, label, cl)
cb = colorbar(ax);
cb.TickDirection = 'in'; cb.LineWidth = P.CB_LW; cb.FontSize = P.FONT_SIZE;
cb.Label.String = label;
cb.Ticks = linspace(cl(1), cl(2), P.CB_NTICKS);
end

function c = abs_cmap(name, n)
if exist('cmocean', 'file') == 2
    c = cmocean(name, n); return
end
if strcmpi(name, 'balance')
    t = linspace(0, 1, n)'; c = zeros(n, 3);
    lo = t <= 0.5; s = t(lo)/0.5;         c(lo,:) = (1-s).*[0.10 0.20 0.60] + s.*[1 1 1];
    hi = ~lo;      s = (t(hi) - 0.5)/0.5; c(hi,:) = (1-s).*[1 1 1] + s.*[0.65 0.05 0.10];
else
    c = flipud(parula(n));
end
end

function bmax = abs_draw_bathy(ax, G, P)
% Model bathymetry (open ocean, 21 colour bands), grey land, blue ice shelf.
% Drawn as one flat truecolor surface: no contour lines.
hold(ax, 'on');
cm = abs_cmap(P.BATHY_CMAP, P.BATHY_NSEG);
bmax = P.BATHY_MAX;
if isempty(bmax), bmax = max(G.Hcol(G.open)); end
if isempty(bmax) || ~(bmax > 0), bmax = 1; end
kc = min(P.BATHY_NSEG, max(1, ceil(G.Hcol / bmax * P.BATHY_NSEG)));
land = ~G.open & ~G.cavity;
RGB = zeros([size(G.Hcol) 3]);
for c = 1:3
    L = reshape(cm(kc(:), c), size(G.Hcol));
    L(land)     = P.LAND_COLOR(c);
    L(G.cavity) = P.ICE_COLOR(c);
    RGB(:,:,c) = L;
end
surface(ax, G.lon, G.lat, -ones(size(G.lon)), RGB, 'EdgeColor', 'none', 'FaceColor', 'flat');
colormap(ax, cm); set(ax, 'CLim', [0 bmax]);
end

function abs_draw_outline(ax, G, P)
% Coastline / ice-front outline only, clipped to the axes.
hold(ax, 'on');
[~, hc] = contour(ax, G.lon, G.lat, double(G.open), [0.5 0.5], 'LineColor', P.COAST_COLOR, 'LineWidth', P.COAST_LW);
hc.Clipping = 'on';
ax.ClippingStyle = 'rectangle';
end

function abs_map_limits(ax, G, P)
xl = P.LON_LIM; yl = P.LAT_LIM;
if isempty(xl), xl = [min(G.lon(:)) max(G.lon(:))]; end
if isempty(yl), yl = [min(G.lat(:)) max(G.lat(:))]; end
set(ax, 'XLim', xl, 'YLim', yl, 'XLimMode', 'manual', 'YLimMode', 'manual', 'Clipping', 'on');
daspect(ax, [1 cosd(mean(yl)) 1]);
end

function abs_placeholder(ax, ttl, msg, P)
set(ax, 'XTick', [], 'YTick', []);
text(ax, 0.5, 0.5, abs_wrap(msg, 46), 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
    'VerticalAlignment', 'middle', 'FontSize', P.FONT_SIZE - 1, 'Interpreter', 'none');
title(ax, ttl, 'Interpreter', 'none', 'FontSize', P.FONT_SIZE);
abs_style(ax, P);
end

function out = abs_wrap(str, w)
words = strsplit(char(str), ' '); lines = {}; cur = '';
for k = 1:numel(words)
    if isempty(cur), cand = words{k}; else, cand = [cur ' ' words{k}]; end
    if numel(cand) > w && ~isempty(cur), lines{end+1} = cur; cur = words{k}; else, cur = cand; end %#ok<AGROW>
end
if ~isempty(cur), lines{end+1} = cur; end
out = strjoin(lines, newline);
end

function abs_save(fig, CFG, name, SAVE_FIG, DPI)
if ~SAVE_FIG, return; end
if ~isfolder(CFG.FIG_DIR), mkdir(CFG.FIG_DIR); end
f = fullfile(CFG.FIG_DIR, [CFG.FIG_PREFIX '_' name '.png']);
exportgraphics(fig, f, 'Resolution', DPI);
fprintf('Saved: %s\n', f);
end

% ------------------------------------------------------------------------
% Catalogue audit (SECTION 2)
% ------------------------------------------------------------------------
function AUD = abs_catalogue_audit(CFG)
root = CFG.OBS_ROOT;
fprintf('\n======================= OBSERVATION CATALOGUE AUDIT =======================\nRoot: %s\n', root);
if ~isfolder(root), error('ABS:noObsRoot', 'Observation root not found: %s', root); end
AUD = struct();
fprintf('\n[1] Directory inventory\n');
top = dir(root); top = top([top.isdir] & ~startsWith({top.name}, '.'));
for t = 1:numel(top)
    F = dir(fullfile(root, top(t).name, '**', '*')); F = F(~[F.isdir] & ~startsWith({F.name}, '.'));
    sub = dir(fullfile(root, top(t).name)); sub = sub([sub.isdir] & ~startsWith({sub.name}, '.'));
    fprintf('  %-40s %4d files %9.1f MB | %s\n', top(t).name, numel(F), sum([F.bytes])/1e6, strjoin({sub.name}, ', '));
end
loose = dir(root); loose = loose(~[loose.isdir] & ~startsWith({loose.name}, '.'));
if ~isempty(loose), fprintf('  root-level files: %s\n', strjoin({loose.name}, ', ')); end
fprintf('\n[2] README files (title, unit tokens, key lines)\n');
rd = dir(fullfile(root, '**', 'README*')); rd = rd(~[rd.isdir] & ~startsWith({rd.name}, '._'));
pat = '(?i)(tracer|covered|coverage|temporal|extent|unit|nmol|umol|µmol|\buM\b|\bnM\b|caveat|correction|not |only|zero|gap|climatolog|depth)';
AUD.readme = struct('path',{},'title',{},'units',{});
for k = 1:numel(rd)
    p = fullfile(rd(k).folder, rd(k).name); txt = fileread(p);
    L = strtrim(splitlines(string(txt)));
    ttl = L(startsWith(L, "#")); if isempty(ttl), ttl = "(no heading)"; else, ttl = ttl(1); end
    key = L(~cellfun('isempty', regexp(cellstr(L), pat, 'once')) & strlength(L) > 0);
    un  = unique(regexp(txt, '(?i)(n|u|µ|micro|nano)mol(e|es)?\s*(/|per|\s)\s*(kg|l)\b|\b(uM|nM|µM)\b', 'match'));
    rel = strrep(p, [root filesep], '');
    fprintf('\n  -- %s\n     %s\n     unit tokens: %s\n', rel, ttl, strjoin(un, ', '));
    for q = 1:min(CFG.AUDIT_PRINT_README_LINES, numel(key)), fprintf('     | %s\n', abs_trunc(key(q), 118)); end
    AUD.readme(end+1) = struct('path', rel, 'title', char(ttl), 'units', {un});
end
fprintf('\n[3] data_summary*.txt (row counts, extents)\n');
ds = dir(fullfile(root, '**', 'data_summary*.txt')); ds = ds(~startsWith({ds.name}, '._'));
pat2 = '(?i)(total rows|rows with valid|latitude +range|longitude +range|column "|constructed from|primary depth|day-of-year|zero data rows|no recognizable)';
for k = 1:numel(ds)
    p = fullfile(ds(k).folder, ds(k).name); L = strtrim(splitlines(string(fileread(p))));
    key = L(~cellfun('isempty', regexp(cellstr(L), pat2, 'once')));
    fprintf('  -- %s\n', strrep(p, [root filesep], ''));
    for q = 1:numel(key), fprintf('     | %s\n', abs_trunc(key(q), 118)); end
end
fprintf('\n[4] Duplicate data files (same name in several folders)\n');
allf = [dir(fullfile(root, '**', '*.csv')); dir(fullfile(root, '**', '*.xlsx'))];
allf = allf(~startsWith({allf.name}, '._'));
[u, ~, ic] = unique(lower({allf.name}));
for k = 1:numel(u)
    rr = allf(ic == k);
    if numel(rr) > 1
        same = numel(unique([rr.bytes])) == 1; s = 'identical size'; if ~same, s = 'SIZES DIFFER'; end
        fprintf('  %s x%d (%s): %s\n', rr(1).name, numel(rr), s, strjoin(strrep({rr.folder}, [root filesep], ''), ' ; '));
    end
end
fprintf('\n[5] Registry vs REAL headers (resolved columns, units, summer coverage)\n');
REG = abs_set_derived(abs_registry(), CFG); SRC = abs_sources(CFG);
okU = {'verified','from_header','from_eml','user_override','config','assumed'};
if CFG.ACCEPT_STANDARD_UNITS, okU{end+1} = 'standard'; end
rows = struct('var',{},'source',{},'role',{},'n_valid',{},'yr',{},'n_used',{},'unit_ok',{});
for s = 1:numel(SRC)
    fprintf('\n  == %s : %s\n     %s\n', SRC(s).id, SRC(s).label, SRC(s).file);
    if ~isempty(SRC(s).note), fprintf('     note: %s\n', SRC(s).note); end
    O = abs_load_source(CFG, SRC(s));
    if ~O.ok
        fprintf('     NOT ROW-LOADED: %s\n', O.msg);
        for m = 1:numel(SRC(s).vars)
            rows(end+1) = struct('var',SRC(s).vars(m).var,'source',SRC(s).id,'role',SRC(s).vars(m).role, ...
                'n_valid',0,'yr',[NaN NaN],'n_used',0,'unit_ok',false); %#ok<AGROW>
        end
        continue
    end
    if contains(SRC(s).file, '*'), fprintf('     file used: %s\n', strrep(O.file, [root filesep], '')); end
    tv = ~isnat(O.time);
    tr = '-'; if any(tv), tr = sprintf('%s to %s', char(min(O.time(tv)),'yyyy-MM-dd'), char(max(O.time(tv)),'yyyy-MM-dd')); end
    fprintf('     rows %d | lat=%s lon=%s depth=%s time=%s | valid times %d (%s)\n', O.n, O.cols.lat, O.cols.lon, ...
        O.cols.depth, O.cols.time, sum(tv), tr);
    if ~isempty(O.depth_note), fprintf('     %s\n', O.depth_note); end
    if O.n == 0, fprintf('     *** header only, ZERO data rows ***\n'); end
    if ~isempty(O.flagcols), fprintf('     flag/QC-like columns present (not applied unless GLODAP): %s\n', strjoin(O.flagcols, ', ')); end
    for q = 1:numel(SRC(s).dup_files)
        if isfile(fullfile(root, SRC(s).dup_files{q})), fprintf('     duplicate copy (loaded once): %s\n', SRC(s).dup_files{q}); end
    end
    if strcmp(SRC(s).id, 'Sherrell2015')
        rdm = fullfile(root, fileparts(SRC(s).file), 'README.md'); tk = {};
        if isfile(rdm), tk = unique(regexp(fileread(rdm), '(?i)nmol\s*/\s*(kg|l)\b|\bnM\b', 'match')); end
        fprintf('     UNIT RECONCILIATION: README tokens {%s}; configured %s; old poster assumed nmol/L (~2.7%% apart).\n', ...
            strjoin(tk, ', '), CFG.SHERRELL_FE_UNIT);
    end
    for m = 1:numel(O.vars)
        V = O.vars(m); ok = isfinite(V.raw) & V.qcpass;
        used = abs_obs_used(O, ok, CFG);
        yr = [NaN NaN]; if any(used), yy = O.time(used).Year; yr = [min(yy) max(yy)]; end
        uok = ~isempty(V.unit_canon) && any(strcmp(V.unit_status, okU));
        col = V.col; if ~V.found, col = 'NOT FOUND'; end
        alt = ''; if numel(V.all_hits) > 1, alt = [' (other candidates: ' strjoin(V.all_hits(2:end), ', ') ')']; end
        ys = '-'; if all(isfinite(yr)), ys = sprintf('%d-%d', yr(1), yr(2)); end
        fprintf('     %-7s <- %-22s %-9s unit "%s" -> %s [%s] | valid %d | summer %d (%s)%s\n', V.var, abs_trunc(col,22), V.role, ...
            V.unit_raw, V.unit_canon, V.unit_status, sum(ok), sum(used), ys, alt);
        rows(end+1) = struct('var',V.var,'source',SRC(s).id,'role',V.role,'n_valid',sum(ok),'yr',yr,'n_used',sum(used),'unit_ok',uok); %#ok<AGROW>
    end
end
fprintf('\n[6] Support for all variables (%s months, obs years %d-%d; before distance/depth matching)\n', ...
    abs_season_label(CFG.SUMMER_MONTHS), CFG.OBS_YEARS(1), CFG.OBS_YEARS(2));
fprintf('  %-7s %-30s %s\n', 'var', 'class', 'detail');
AUD.class = struct('var',{},'class',{},'detail',{});
for v = 1:numel(REG)
    I = rows(strcmp({rows.var}, REG(v).name)); dr = I(strcmp({I.role}, 'direct'));
    if isempty(I), cl = 'NO OBSERVATIONS'; dt = REG(v).note;
    elseif ~isempty(dr) && any([dr.n_used] > 0 & [dr.unit_ok])
        cl = 'SUMMER OBS, UNITS OK'; q = dr([dr.n_used] > 0 & [dr.unit_ok]);
        dt = strjoin(arrayfun(@(x) sprintf('%s n=%d (%d-%d)', x.source, x.n_used, x.yr(1), x.yr(2)), q, 'UniformOutput', false), ', ');
    elseif ~isempty(dr) && any([dr.n_used] > 0)
        cl = 'SUMMER OBS, UNITS UNVERIFIED'; q = dr([dr.n_used] > 0);
        dt = strjoin(arrayfun(@(x) sprintf('%s n=%d', x.source, x.n_used), q, 'UniformOutput', false), ', ');
    elseif ~isempty(dr) && any([dr.n_valid] > 0), cl = 'NO SUMMER OBS'; dt = strjoin(unique({dr.source}), ', ');
    elseif any(strcmp({I.role}, 'nocoords')), cl = 'NO COORDINATES'; dt = strjoin(unique({I.source}), ', ');
    elseif any(strcmp({I.role}, 'proxy')),    cl = 'PROXY ONLY (not used)'; dt = strjoin(unique({I.source}), ', ');
    else, cl = 'NO VALID DATA IN FILES'; dt = strjoin(unique({I.source}), ', ');
    end
    if ~REG(v).in_all, cl = [cl ' [derived]']; end
    fprintf('  %-7s %-30s %s\n', REG(v).name, cl, dt);
    AUD.class(end+1) = struct('var', REG(v).name, 'class', cl, 'detail', dt);
end
fprintf('\n  ASPIRE DIN is combined N: only compared with derived DIN, never NO3.\n');
fprintf('  Phyto (model c-groups) has no phytoplankton-carbon observations in this catalogue.\n');
fprintf('==========================================================================\n');
end

% ------------------------------------------------------------------------
% Model-only ranges (Figure 2) and observation inventory (Figure 0)
% ------------------------------------------------------------------------
function MR = abs_model_ranges(CFG, REG, SEL, SUP, G, W)
% JFM-mean model field at one level, only for variables with no matched obs.
SW = find([W.summer]); MR = cell(1, numel(SEL));
kl = CFG.MODEL_RANGE_LEVEL;
wet = G.hFacC(:,:,kl) > 0;
for a = 1:numel(SEL)
    if SUP(a).nmatch > 0 || isempty(SW), continue; end
    R = REG(SEL(a)); acc = zeros(CFG.NX, CFG.NY); nw = 0;
    for w = SW
        f2 = zeros(CFG.NX, CFG.NY); ok = true;
        for f = 1:numel(R.model_fields)
            x = abs_read_level(W, w, R.model_fields{f}, kl, CFG);
            if isempty(x), ok = false; break; end
            f2 = f2 + x;
        end
        if ok, acc = acc + f2; nw = nw + 1; end
    end
    if nw == 0, continue; end
    v = acc(wet) / nw; v = v(isfinite(v));
    MR{a} = struct('vals', v, 'nwin', nw, 'depth', -G.RC(kl));
    fprintf('[model range] %-6s level %d (%.0f m): %d windows, %d cells\n', R.name, kl, -G.RC(kl), nw, numel(v));
end
end

function x = abs_read_level(W, w, field, kl, CFG)
% One horizontal level of one field from one window (contiguous read).
x = [];
for g = 1:numel(W(w).groups)
    Gr = W(w).groups(g); fidx = find(strcmp(Gr.flds, field), 1);
    if isempty(fidx), continue; end
    fid = fopen(Gr.data, 'r', 'ieee-be');
    if fid < 0, return; end
    c = onCleanup(@() fclose(fid));
    fseek(fid, ((fidx-1)*CFG.NX*CFG.NY*CFG.NZ + (kl-1)*CFG.NX*CFG.NY) * Gr.bytes, 'bof');
    x = reshape(fread(fid, CFG.NX*CFG.NY, [Gr.prec '=>double']), CFG.NX, CFG.NY);
    return
end
end

function INV = abs_obs_inventory(CFG, G, CATS, edges, months)
% All valid observations (QC applied, units not required), grouped by category.
% months = 1:12 keeps every row including undated ones; otherwise only dated
% rows in those months are kept.
SRC = abs_sources(CFG); nc = numel(CATS);
allyear = isequal(sort(months(:))', 1:12);
bb  = [min(G.lon(:)) max(G.lon(:)) min(G.lat(:)) max(G.lat(:))];
A = cell(1, nc);
for k = 1:nc
    A{k} = struct('lon',[],'lat',[],'stn',strings(0,1),'yr',[],'z',[],'src',strings(0,1), ...
                  'vc',containers.Map('KeyType','char','ValueType','double'),'n_out',0);
end
INV = struct(); INV.notes = {};
if allyear, INV.month_label = 'all months'; else, INV.month_label = sprintf('months %s', mat2str(months)); end
fprintf('[inventory] loading all sources from %s (%s)\n', CFG.OBS_ROOT, INV.month_label);
for s = 1:numel(SRC)
    if strcmp(SRC(s).kind, 'nocoords')
        INV.notes{end+1} = sprintf('%s has no coordinates (not mapped).', SRC(s).id); continue
    elseif strcmp(SRC(s).kind, 'climatology')
        INV.notes{end+1} = sprintf('%s is a gridded climatology, not observations (not shown).', SRC(s).id); continue
    end
    O = abs_load_source(CFG, SRC(s));
    if ~O.ok, INV.notes{end+1} = sprintf('%s not loaded: %s', SRC(s).id, O.msg); continue; end
    yr = nan(O.n,1); mo = nan(O.n,1); tv = ~isnat(O.time);
    yr(tv) = O.time(tv).Year; mo(tv) = O.time(tv).Month;
    keepm = ismember(mo, months) | (allyear & ~tv);
    pos = isfinite(O.lon) & isfinite(O.lat) & keepm;
    inb = pos & O.lon >= bb(1) & O.lon <= bb(2) & O.lat >= bb(3) & O.lat <= bb(4);
    for k = 1:nc
        has = false(O.n,1);
        for m = 1:numel(O.vars)
            V = O.vars(m);
            if ~V.found || ~any(strcmp(V.var, CATS(k).vars)), continue; end
            okv = isfinite(V.raw) & V.qcpass & pos;
            if ~any(okv), continue; end
            has = has | okv;
            nin = sum(okv & inb);
            if nin > 0
                if isKey(A{k}.vc, V.var), A{k}.vc(V.var) = A{k}.vc(V.var) + nin; else, A{k}.vc(V.var) = nin; end
            end
        end
        A{k}.n_out = A{k}.n_out + sum(has & ~inb);
        sel = has & inb;
        A{k}.lon = [A{k}.lon; O.lon(sel)];  A{k}.lat = [A{k}.lat; O.lat(sel)];
        A{k}.stn = [A{k}.stn; O.station(sel)]; A{k}.yr = [A{k}.yr; yr(sel)];
        A{k}.z   = [A{k}.z; O.depth(sel)];    A{k}.src = [A{k}.src; repmat(string(SRC(s).id), sum(sel), 1)];
    end
end
allyr = [];
for k = 1:nc, allyr = [allyr; A{k}.yr]; end %#ok<AGROW>
INV.years = unique(allyr(isfinite(allyr)))';
INV.year_counts  = zeros(numel(INV.years), nc);
INV.depth_counts = zeros(numel(edges)-1, nc);
INV.depth_labels = arrayfun(@(q) sprintf('%g-%g', edges(q), edges(q+1)), 1:numel(edges)-1, 'UniformOutput', false);
INV.cat = cell(1, nc); allst = strings(0,1); INV.total_bt = 0;
for k = 1:nc
    C = A{k}; D = struct();
    [~, ia] = unique(C.stn);
    D.lon = C.lon(ia); D.lat = C.lat(ia); D.n_st = numel(ia); D.n_bt = numel(C.lon);
    for y = 1:numel(INV.years), INV.year_counts(y,k) = sum(C.yr == INV.years(y)); end
    INV.depth_counts(:,k) = histcounts(C.z, edges)';
    fy = C.yr(isfinite(C.yr));
    if isempty(fy), D.years = 'no dates'; else, D.years = sprintf('%d-%d', min(fy), max(fy)); end
    if any(~isfinite(C.yr)), D.years = sprintf('%s (%d undated)', D.years, sum(~isfinite(C.yr))); end
    vt = {};
    for v = 1:numel(CATS(k).vars)
        if isKey(C.vc, CATS(k).vars{v}), vt{end+1} = sprintf('%s %d', CATS(k).vars{v}, C.vc(CATS(k).vars{v})); end %#ok<AGROW>
    end
    if isempty(vt), D.vars_text = 'no valid values'; else, D.vars_text = strjoin(vt, ', '); end
    if isempty(C.src), D.srcs_text = 'none'; else, D.srcs_text = strjoin(cellstr(unique(C.src)), ', '); end
    if C.n_out > 0, D.srcs_text = sprintf('%s; %d more outside the model domain', D.srcs_text, C.n_out); end
    INV.cat{k} = D; allst = [allst; C.stn]; INV.total_bt = INV.total_bt + D.n_bt; %#ok<AGROW>
    fprintf('   %-32s %6d samples %5d stations  %s | %s\n', CATS(k).name, D.n_bt, D.n_st, D.years, D.vars_text);
end
INV.total_st = numel(unique(allst));
end
