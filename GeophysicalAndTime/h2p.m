function POut = h2p(alt)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
%convert altitudes to pressures, using the U.S. Standard Atmosphere, 1976
%
%inputs:
%   alt - geometric altitude, in km (any size of array is fine)
%outputs:
%   POut - atmospheric pressure, in hPa. NaN outside -5 to 149 km
%
%up to 86 km this uses the standard's equations (18), (23), (33a) and (33b), pp. 8-12
%above 86 km it interpolates log(pressure) linearly between the values of the standard's Table I, p. 68
%the constants below are duplicated in p2h.m - keep the two copies identical
%
%source: U.S. Standard Atmosphere, 1976, NOAA-S/T 76-1562 / NASA-TM-X-74335 (values checked against it 2026/11/25)
%Python equivalent: atmosgw.curate.atmosphere.height_to_pressure
%
%Corwin Wright, c.wright@bath.ac.uk, 2025/04/02 (full rewrite of older 2023 version to properly vectorise,
%which was itself based on much older code by Neil)
%
%change log:
%  2026/11/25 [Claude] rewritten to implement the standard properly (was isothermal layers between 7 pressures)
%  2026/11/25 [Claude] constants included here, so the function needs no other file
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

S = constants();
z = double(alt);
POut = NaN(size(z));

%geopotential altitude, eq (18)
H = S.r0.*z./(S.r0 + z);

%up to 86 km (84.852 km'): equations
Low = isfinite(H) & z >= S.MinAlt & H <= S.Hb(end);
h = H(Low); h = h(:);
b = max(sum(h >= S.Hb(1:end-1),2),1);   %layer of each point
Pb = S.Pb(b)'; Tb = S.Tb(b)'; L = S.L(b)'; dH = h - S.Hb(b)';
P = Pb.*(Tb./(Tb + L.*dH)).^(S.k./L);  %eq (33a)
Iso = L == 0;
P(Iso) = Pb(Iso).*exp(-S.k.*dH(Iso)./Tb(Iso));  %eq (33b)
POut(Low) = P;

%86 to 149 km: Table I, log(pressure) linear in height
%the equations end 5 cm below 86 km, and the table's 86 km value is used in between
High = isfinite(z) & ~Low & H > S.Hb(end) & z <= S.TableZ(end);
POut(High) = exp(interp1(S.TableZ,log(S.TableP),max(z(High),S.TableZ(1)),'linear'));

end

function S = constants()
%constants of the U.S. Standard Atmosphere, 1976 (identical copy in h2p.m and p2h.m)

%table 2 (p. 2) and p. 9
S.g0 = 9.80665;      %g0', m2 s-2 m'-1
S.Rs = 8.31432e3;    %R*, N m kmol-1 K-1
S.M0 = 28.9644;      %M0, kg kmol-1
S.r0 = 6356.766;     %r0, km
S.T0 = 288.15;       %K
S.P0 = 1013.25;      %hPa

%layer base geopotential heights and temperature gradients, table 4 (p. 3)
S.Hb = [0, 11, 20, 32, 47, 51, 71, 84.8520];      %km'
S.L  = [-6.5, 0.0, 1.0, 2.8, 0.0, -2.8, -2.0];    %K/km'
S.k  = S.g0.*S.M0./S.Rs.*1e3;                     %g0' M0 / R*, K/km'

%base temperatures (K) and pressures (hPa) of each layer, eqs (23), (33a), (33b)
S.Tb = S.T0; S.Pb = S.P0;
for b=1:1:numel(S.L)-1
  dH = S.Hb(b+1) - S.Hb(b);
  S.Tb(b+1) = S.Tb(b) + S.L(b).*dH;
  if S.L(b) == 0; S.Pb(b+1) = S.Pb(b).*exp(-S.k.*dH./S.Tb(b));
  else;           S.Pb(b+1) = S.Pb(b).*(S.Tb(b)./(S.Tb(b) + S.L(b).*dH)).^(S.k./S.L(b));
  end
end

%lowest valid geometric altitude, km
S.MinAlt = -5;

%Table I (p. 68): geometric altitude (km) and pressure (hPa), 86 to 149 km
S.TableZ = [86:0.5:99.5, 100:1:149];
S.TableP = [3.7338e-3, 3.4163e-3, 3.1259e-3, 2.8602e-3, 2.6173e-3, 2.3951e-3, ...
            2.1919e-3, 2.0060e-3, 1.8359e-3, 1.6804e-3, 1.5381e-3, 1.4078e-3, ...
            1.2887e-3, 1.1798e-3, 1.0801e-3, 9.8896e-4, 9.0560e-4, 8.2937e-4, ...
            7.5966e-4, 6.9592e-4, 6.3765e-4, 5.8439e-4, 5.3571e-4, 4.9122e-4, ...
            4.5057e-4, 4.1342e-4, 3.7948e-4, 3.4846e-4, ...   %86-99.5 km, 0.5 km steps
            3.2011e-4, 2.7192e-4, 2.3144e-4, 1.9742e-4, 1.6882e-4, 1.4477e-4, ...
            1.2454e-4, 1.0751e-4, 9.3188e-5, 8.1142e-5, 7.1042e-5, 6.2614e-5, ...
            5.5547e-5, 4.9570e-5, 4.4473e-5, 4.0096e-5, 3.6312e-5, 3.3022e-5, ...
            3.0144e-5, 2.7615e-5, 2.5382e-5, 2.3401e-5, 2.1635e-5, 2.0055e-5, ...
            1.8635e-5, 1.7354e-5, 1.6194e-5, 1.5141e-5, 1.4183e-5, 1.3307e-5, ...
            1.2505e-5, 1.1769e-5, 1.1092e-5, 1.0468e-5, 9.8907e-6, 9.3568e-6, ...
            8.8617e-6, 8.4018e-6, 7.9739e-6, 7.5751e-6, 7.2028e-6, 6.8550e-6, ...
            6.5294e-6, 6.2243e-6, 5.9380e-6, 5.6691e-6, 5.4162e-6, 5.1781e-6, ...
            4.9538e-6, 4.7421e-6];                                  %100-149 km, 1 km steps
end
