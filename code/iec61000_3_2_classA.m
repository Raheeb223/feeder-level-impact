function lim = iec61000_3_2_classA(H)
%IEC61000_3_2_CLASSA  IEC 61000-3-2 Class A limits (A rms) for harmonic orders 1..H.
%   Odd:  h3 2.30, h5 1.14, h7 0.77, h9 0.40, h11 0.33, h13 0.21, 15<=h<=39: 0.15*15/h
%   Even: h2 1.08, h4 0.43, h6 0.30, 8<=h<=40: 0.23*8/h.  No limit above h = 40.
%   Applies to equipment with input current <= 16 A per phase; equipment not in
%   Classes B, C or D (as battery chargers above 600 W) belongs to Class A.
%   Values as summarised in the standard's Table 1 (see TODO_AUTHOR: check edition).
if nargin < 1, H = 40; end
lim = inf(H, 1);
odd = containers.Map({3, 5, 7, 9, 11, 13}, {2.30, 1.14, 0.77, 0.40, 0.33, 0.21});
for h = 2:min(H, 40)
    if mod(h, 2) == 1
        if isKey(odd, h), lim(h) = odd(h); else, lim(h) = 0.15*15/h; end
    else
        switch h
            case 2, lim(h) = 1.08;
            case 4, lim(h) = 0.43;
            case 6, lim(h) = 0.30;
            otherwise, lim(h) = 0.23*8/h;
        end
    end
end
end
