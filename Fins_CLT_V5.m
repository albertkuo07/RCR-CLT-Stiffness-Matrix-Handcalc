% RCR Structures - Fins
% Responsible Engineers: Albert Kuo & Mya Taheri
% Classical Laminate Theory predicts stress, strain, and deformation in thin multi-layered composite plates

% 5 assumptions are made here
% 1. These plates are infinitesimally thin (can be treated as a 2d surface)
% 2. Perfect bonds between layers; Continuous displacements across ply interfaces
% 3. Kirchhoff Hypothesis: A line that was originally straight and perpendicular to the middle plane of a plate remains straight and normal to the deformed middle surface 
% 4. Out of plane stress are 0 in each ply
% TLDR: Gamma(1,3) and Gamma(2,3) = 0; Sigma(3) = 0
% 5. Each play follows Hook's Law, linear relationship

% Units: in, psi, lbf, lbf*in. 
% Axis: x = span (root -> tip, away from body), y = chord (leading edge -> trailing edge),
%       z = right-handed (perpendicular to the fin face). Ply angles measured from +x toward +y.
clear; clc;

% Fin Geometry
cr       = 17;      % in, root chord
ct       = 5;       % in, tip chord
b        = 5.75;    % in, span
sweepDeg = 45;      % deg, LE sweep

% Applied Loads
Fn      = 47;     % lbf, normal force, +z
Fax     = 7.8;     % lbf, axial (drag) force, +y
MrootY  = 110.5;   % lbf*in, root bending moment from Fn (+y)
MrootZ  = 8.605;   % lbf*in, root moment from Fax (+z)
eOffset = 0;        % in
applyInPlaneMoment = false;

% Laminate Orientation
skin     = [90 0 45 -45];  
g10Angle = 0;              % deg
plyT     = 0.015;          % in
coreT    = 0.125;          % in

% Failure Checks
%   FoS = allowable / applied stress
%   MS  = FoS / FS - 1 = allowable/(FS*stress) - 1
FS        = 3;
knockdown = 1.0;    
printDetail = true;

% Flutter Check (NACA TN 4197)
aSound          = 1143.21; % ft/s, local speed of sound
Pair            = 12.28;   % psi,  local static air pressure
Vmax            = 761.15;  % ft/s, maximum velocity
hMax            = 2239.60; % ft,   altitude at max velocity
p0              = 14.696;  % psi,  sea-level standard static pressure
GEfactor        = 1;
GEuser          = 1900000;
flutterSFmin    = 3;       % minimum required flutter safety factor  (Vflutter / Vmax)
flutterSFtarget = 4;       % preferred flutter safety factor

caseNames = ["low", "nominal", "high"];
modes = ["Fiber (sig1)", "Transverse (sig2)", "Shear (tau12)"];
surfs = ["bottom", "top"];

% Additional Info
S      = 0.5*(cr + ct)*b;                    % planform area, in^2
AR     = b^2 / S;                            % aspect ratio (b^2/S)
taper  = ct / cr;
ycp    = b*(cr + 2*ct) / (3*(cr + ct));      % spanwise centroid of a uniform load
midTipX  = b*tand(sweepDeg) + ct/2;          % mid-chord position at the tip
midSweep = atand((midTipX - cr/2) / b);      % mid-chord sweep angle

if isnan(MrootY), MrootY = Fn  * ycp; end
if isnan(MrootZ), MrootZ = Fax * ycp; end

Nxy = Fax / cr;                             
Mx  = MrootY / cr;                    
Mxy = Fn * eOffset / (2*cr);             
Nx  = 0;                          
if applyInPlaneMoment, Nx = 6*MrootZ / cr^2; end  
loadVec = [Nx 0 Nxy Mx 0 Mxy]';

% Input summary tables
geomT = table(["Root chord"; "Tip chord"; "Span"; "LE sweep"; "Planform area"; "Aspect ratio"; "Taper ratio"; "Mid-chord sweep"; "Load centroid (ycp)"], ...
    round([cr; ct; b; sweepDeg; S; AR; taper; midSweep; ycp], 3), ...
    ["in"; "in"; "in"; "deg"; "in^2"; "-"; "-"; "deg"; "in"], ...
    'VariableNames', {'Parameter', 'Value', 'Units'});
fprintf('Fin Geometry\n');
disp(geomT);

loadT = table(["Nx"; "Ny"; "Nxy"; "Mx"; "My"; "Mxy"], round(loadVec, 3), ["lbf/in"; "lbf/in"; "lbf/in"; "lbf*in/in"; "lbf*in/in"; "lbf*in/in"], 'VariableNames', {'Entry', 'Value', 'Units'});
fprintf('Load Vector (per unit root width)\n');
disp(loadT);

% Pre-tests
cTest = getMaterials(2, plyT, coreT);
r0  = analyze(0,  cTest, zeros(6,1));
r90 = analyze(90, cTest, zeros(6,1));
assert(abs(r0.Ex  - cTest.E1)/cTest.E1 < 1e-9, '0 deg ply: Ex should equal E1');
assert(abs(r90.Ex - cTest.E2)/cTest.E2 < 1e-9, '90 deg ply: Ex should equal E2');
aTest = struct('Xt',200,'Xc',100,'Yt',50,'Yc',50,'S',50);
msTest = marginOfSafety([100 0 0], aTest, 1);
assert(abs(msTest(1) - 1) < 1e-12, 'MS test: 200/100 - 1 should be 1');

msTest = marginOfSafety([-100 0 0], aTest, 2);
assert(abs(msTest(1) - (-0.5)) < 1e-12, 'MS test: 100/(2*100) - 1 should be -0.5');
fprintf('Self-tests passed.\n\n');

% Storage for the summary tables printed after the loop
stiffRows  = zeros(3, 12);
sumCase    = strings(6,1);  sumMat  = strings(6,1);  sumVerdict = strings(6,1);
sumSurf    = strings(6,1);  sumMode = strings(6,1);
sumMS      = nan(6,1);      sumFoS  = nan(6,1);
sumPly     = nan(6,1);      sumAng  = nan(6,1);
row = 0;

% Runs all 3 (low, nominal, high cases)
for ci = 1:3
    [carbon, g10] = getMaterials(ci, plyT, coreT);
    [angles, mats, names] = buildLayup(carbon, g10, skin, g10Angle);
    [allowC, allowG] = getAllowables(knockdown);
    nPly = numel(angles);

    rs = {analyze(angles, mats, loadVec), analyze(angles, mats, -loadVec)};

    MSgrid = nan(nPly, 2, 3);   % margin of safety per ply
    Sgrid  = nan(nPly, 2, 3);   % stress (psi)

    for k = 1:nPly
        if names(k) == "G10", allow = allowG; else, allow = allowC; end
        zz = [rs{1}.z0s(k) rs{1}.z1s(k)];            
        for j = 1:2
            Sb = zeros(2,3);  Mb = zeros(2,3);
            for si = 1:2
                r = rs{si};
                s = (Tmat(angles(k)) * (r.Qbs(:,:,k) * (r.eps0 + zz(j)*r.kappa)))';   % [sig1 sig2 tau12]
                Sb(si,:) = s;
                Mb(si,:) = marginOfSafety(s, allow, FS);
            end
            [mv, idx] = min(Mb, [], 1);
            MSgrid(k,j,:) = mv;
            for m = 1:3, Sgrid(k,j,m) = Sb(idx(m), m); end
        end
    end

    % Laminate stiffness for this case (stored for the stiffness table below)
    r1 = rs{1};
    stiffRows(ci,:) = [r1.Ex/1e6, r1.Ey/1e6, r1.Gxy/1e6, r1.Exb/1e6, r1.Eyb/1e6, r1.Gxyb/1e6, ...
                       r1.D(1,1), r1.D(2,2), r1.D(3,3), r1.D(1,3), r1.A(1,3), max(abs(r1.B(:)))];

    fprintf(' %s case \n', upper(char(caseNames(ci))));
    fprintf('Total thickness %.3f in | FS = %g | carbon strength knockdown = %g\n\n', r1.H, FS, knockdown);

    if printDetail
        % Flatten the (ply x surface x mode) grids into one row per ply surface
        Sflat  = reshape(permute(Sgrid,  [2 1 3]), 2*nPly, 3);
        MSflat = reshape(permute(MSgrid, [2 1 3]), 2*nPly, 3);
        % Actual factor of safety = allowable / applied stress = (MS + 1) * FS
        FSflat = (MSflat + 1) * FS;
        plyT_ = table( ...
            repelem((1:nPly)', 2), repelem(names(:), 2), repelem(angles(:), 2), repmat(surfs(:), nPly, 1), ...
            round(Sflat(:,1)), round(Sflat(:,2)), round(Sflat(:,3)), ...
            round(MSflat(:,1), 2), round(FSflat(:,1), 2), ...
            round(MSflat(:,2), 2), round(FSflat(:,2), 2), ...
            round(MSflat(:,3), 2), round(FSflat(:,3), 2), ...
            'VariableNames', {'Ply', 'Material', 'Angle_deg', 'Surface', ...
                              'Sig1_psi', 'Sig2_psi', 'Tau12_psi', ...
                              'MS_Fiber', 'FoS_Fiber', 'MS_Trans', 'FoS_Trans', 'MS_Shear', 'FoS_Shear'});
        disp(plyT_);
    end

    % Minimum margins for this case
    mats2 = ["carbon", "G10"];
    for q = 1:2
        res = findMin(MSgrid, names == mats2(q), angles, modes, surfs);
        row = row + 1;
        sumCase(row) = caseNames(ci);
        sumMat(row)  = mats2(q);
        if res.found
            sumMS(row) = res.ms;   sumFoS(row) = (res.ms + 1) * FS;
            sumPly(row) = res.ply;   sumAng(row) = res.angle;
            sumSurf(row) = res.surf;   sumMode(row) = res.mode;
            if res.ms >= 0, sumVerdict(row) = "PASS"; else, sumVerdict(row) = "FAIL"; end
        else
            sumVerdict(row) = "n/a";   sumSurf(row) = "-";   sumMode(row) = "-";
        end
    end
    fprintf('\n');
end

%  Final summary tables
fprintf('Margin of Safety and Factor of Safety (MS >= 0 passes)\n');
sumT = table(sumCase, sumMat, round(sumMS, 2), round(sumFoS, 2), sumVerdict, sumPly, sumAng, sumSurf, sumMode, ...
    'VariableNames', {'Case', 'Material', 'Min_MS', 'Min_FoS', 'Verdict', 'Ply', 'Angle_deg', 'Surface', 'Mode'});
disp(sumT);

fprintf('Laminate Stiffness\n');
fprintf('Ex, Ey, Gxy, Ex_b, Ey_b, Gxy_b in Msi; D11, D22, D66, D16 in lbf*in; A16 in lbf/in; maxB in lbf\n');
stiffT = array2table([round(stiffRows(:,1:6), 2), round(stiffRows(:,7:11), 1), stiffRows(:,12)], ...
    'VariableNames', {'Ex', 'Ey', 'Gxy', 'Ex_b', 'Ey_b', 'Gxy_b', 'D11', 'D22', 'D66', 'D16', 'A16', 'maxB'}, ...
    'RowNames', cellstr(caseNames));
disp(stiffT);

% ---------- Flutter check ----------
% NACA TN 4197 (Martin, 1958), Eq. 18:
%   Vf = a * sqrt( G_E / ( X * (lambda+1)/2 * (p/p0) ) ),     X = 39.3*A^3 / ( (t/c)^3 * (A+2) )
%   Geq = 12*D66/H^3   (shear modulus of an isotropic plate with the same twist stiffness)
Htot  = r1.H;                            % in, total laminate thickness
tc    = Htot / cr;                       % thickness / root chord
Geq   = 12 * stiffRows(:,9) / Htot^3;    % psi (low, nominal, high), from D66
Xpar  = 39.3 * AR^3 / (tc^3 * (AR + 2)); % psi, NACA "X" parameter
den   = Xpar * (taper + 1) / 2 * (Pair / p0);
GEclt = GEfactor * Geq;
Vfclt = aSound * sqrt(GEclt ./ den);
SFclt = Vfclt / Vmax;
Vfuser = aSound * sqrt(GEuser / den);
SFuser = Vfuser / Vmax;

% Both G_E conventions side by side
SF_airfoil = aSound * sqrt(Geq ./ den) / Vmax;         % G_E = Geq
SF_plate   = aSound * sqrt(2 * Geq ./ den) / Vmax;     % G_E = 2*Geq

allGE = [GEclt; GEuser];
allVf = [Vfclt; Vfuser];
allSF = [SFclt; SFuser];
allCases = ["Low (CLT)"; "Nominal (CLT)"; "High (CLT)"; "User Input"];
allVerdict = strings(4,1);
for ci = 1:4
    if allSF(ci) >= flutterSFtarget
        allVerdict(ci) = string(sprintf('PASS (>= %g)', flutterSFtarget));
    elseif allSF(ci) >= flutterSFmin
        allVerdict(ci) = string(sprintf('PASS (>= %g only)', flutterSFmin));
    else
        allVerdict(ci) = string(sprintf('FAIL (< %g)', flutterSFmin));
    end
end

fprintf('Flutter Check (NACA TN 4197)\n');
fprintf('Flight condition: altitude %g ft, a = %.1f ft/s, p = %.2f psi (p0 = %.3f psi), Vmax = %.1f ft/s (Mach %.2f)\n', hMax, aSound, Pair, p0, Vmax, Vmax/aSound);
fprintf('G_E source: CLT, G_E = %g x Geq, plus user-supplied value\n', GEfactor);
fprintf('A = %.3f | lambda = %.3f | thickness = %.3f in | t/c (root) = %.4f | X = %.3e psi | mid-chord sweep = %.1f deg\n', AR, taper, Htot, tc, Xpar, midSweep);
flutT = table(allCases, round(allGE/1e6, 2), round(allVf), round(allVf/aSound, 2), repmat(round(Vmax), 4, 1), round(allSF, 2), allVerdict, ...
    'VariableNames', {'Case', 'GE_Msi', 'Vflutter_fts', 'Vflutter_Mach', 'Vmax_fts', 'Flutter_SF', 'Verdict'});
disp(flutT);

% Local Functions
function [carbon, g10] = getMaterials(i, plyT, coreT)
    % i = 1 (low), 2 (nominal), 3 (high)
    sel = @(v) v(i);                        
    % UD carbon/epoxy material properties
    carbon = struct('E1', sel([15.5e6 17.5e6 20.5e6]), 'E2', sel([1.2e6  1.4e6  1.7e6]), 'G12', sel([0.65e6 0.80e6 1.0e6]), 'nu12', sel([0.28   0.30   0.32]), 't', plyT);
    % Woven G10 Material Properties
    g10 = struct('E1', sel([2.4e6  2.7e6  3.5e6]), 'E2', sel([2.2e6  2.4e6  3.0e6]), 'G12', sel([0.43e6 0.58e6 0.72e6]), 'nu12', sel([0.12 0.13 0.14]), 't', coreT);
end

function [aC, aG] = getAllowables(knockdown)
    aC = struct('Xt', 217.6e3*knockdown, 'Xc', 174.0e3*knockdown, 'Yt',   7.25e3*knockdown, 'Yc',  36.3e3*knockdown, 'S', 10.2e3*knockdown);
    aG = struct('Xt', 45e3, 'Xc', NaN, 'Yt', 38e3, 'Yc', NaN, 'S', NaN);
end

function ms = marginOfSafety(s, a, FS)
    if s(1) >= 0, A1 = a.Xt; else, A1 = a.Xc; end
    if s(2) >= 0, A2 = a.Yt; else, A2 = a.Yc; end
    ms = [msCalc(A1, abs(s(1)), FS), msCalc(A2, abs(s(2)), FS), msCalc(a.S, abs(s(3)), FS)];
end

function m = msCalc(allow, stress, FS)
    if isnan(allow)
        m = NaN;                  
    elseif stress < 1e-6
        m = Inf;                  
    else
        m = allow / (FS * stress) - 1;
    end
end

function res = findMin(MSgrid, plyMask, angles, modes, surfs)
    % Finds the smallest finite margin among the plies selected by plyMask
    res = struct('found', false, 'ms', NaN, 'ply', NaN, 'angle', NaN, 'surf', "", 'mode', "");
    best = Inf;
    for k = find(plyMask)
        for j = 1:2
            for m = 1:3
                v = MSgrid(k,j,m);
                if ~isnan(v) && v < best
                    best = v;
                    res = struct('found', true, 'ms', v, 'ply', k, 'angle', angles(k), ...
                                 'surf', surfs(j), 'mode', modes(m));
                end
            end
        end
    end
end

function [angles, mats, names] = buildLayup(carbon, g10, skin, g10Angle)
    n = numel(skin);
    angles = [fliplr(skin), g10Angle, skin];
    mats   = [repmat(carbon,1,n), g10, repmat(carbon,1,n)];
    names  = [repmat("carbon",1,n), "G10", repmat("carbon",1,n)];
end

function r = analyze(angles, mats, loadVec)
    n = numel(angles);
    H = sum([mats.t]);
    z = -H/2;                           
    A = zeros(3);  B = zeros(3);  D = zeros(3);
    Qbs = zeros(3,3,n);  z0s = zeros(1,n);  z1s = zeros(1,n);
    for k = 1:n
        m  = mats(k);
        z0 = z;  z1 = z + m.t;  z = z1;
        Qb = Qbar(m, angles(k));
        A = A + Qb * (z1 - z0);
        B = B + 0.5 * Qb * (z1^2 - z0^2);
        D = D + (1/3) * Qb * (z1^3 - z0^3);
        Qbs(:,:,k) = Qb;  z0s(k) = z0;  z1s(k) = z1;
    end
    a = inv(A);  d = inv(D);
    r.H = H;  r.A = A;  r.B = B;  r.D = D;
    r.Qbs = Qbs;  r.z0s = z0s;  r.z1s = z1s;
    r.Ex  = 1/(a(1,1)*H);  r.Ey  = 1/(a(2,2)*H);  r.Gxy  = 1/(a(3,3)*H);
    r.Exb = 12/(d(1,1)*H^3);  r.Eyb = 12/(d(2,2)*H^3);  r.Gxyb = 12 * D(3,3) / H^3;;
    r.eps0 = zeros(3,1);  r.kappa = zeros(3,1);
    if any(loadVec)
        sol = [A B; B D] \ loadVec;
        r.eps0 = sol(1:3);  r.kappa = sol(4:6);
    end
end

function Q = Qmat(m)
    nu21 = m.nu12 * m.E2 / m.E1;        
    d = 1 - m.nu12 * nu21;
    Q = [ m.E1/d,          m.nu12*m.E2/d,  0;
          m.nu12*m.E2/d,   m.E2/d,         0;
          0,               0,              m.G12 ];
end

function T = Tmat(thDeg)
    c = cosd(thDeg);  s = sind(thDeg);
    T = [ c*c,  s*s,   2*c*s;
          s*s,  c*c,  -2*c*s;
         -c*s,  c*s,   c*c - s*s ];
end

function Qb = Qbar(m, thDeg)
    T = Tmat(thDeg);
    R = diag([1 1 2]);                        
    Qb = inv(T) * Qmat(m) * R * T * inv(R);
end