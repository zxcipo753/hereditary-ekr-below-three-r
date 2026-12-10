"""Verify the finite rank-four cases controlled by intersecting triple transversals.

No external file or third-party library is required.
"""
from base64 import b85decode
from fractions import Fraction
from functools import lru_cache
from itertools import permutations
import json
from lzma import decompress


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


ORDER = 7
FULL = (1 << ORDER) - 1
SIZE = [bin(s).count('1') for s in range(FULL + 1)]
TRIPLES = [s for s in range(FULL + 1) if SIZE[s] == 3]
STATES = [s for s in range(FULL + 1) if SIZE[s] <= 4]


def permutations_on_subsets():
    maps = []
    for p in permutations(range(ORDER)):
        images = [0] * (FULL + 1)
        for mask in range(1, FULL + 1):
            bit = mask & -mask
            images[mask] = images[mask ^ bit] | (1 << p[bit.bit_length() - 1])
        maps.append(images)
    return maps


def count_intersecting_triple_families():
    disjoint = [sum(1 << j for j, t in enumerate(TRIPLES) if t & s == 0) for s in TRIPLES]

    @lru_cache(None)
    def count(available):
        if not available:
            return 1
        first = available & -available
        rest = available ^ first
        return count(rest) + count(rest & ~disjoint[first.bit_length() - 1])

    return count((1 << len(TRIPLES)) - 1)


def orbit_data(triples, maps):
    chosen = set(triples)
    stabilizer = [p for p in maps if all(p[t] in chosen for t in triples)]
    canonical = min(tuple(sorted(p[t] for t in triples)) for p in maps)
    orbits = sorted({tuple(sorted({p[s] for p in stabilizer})) for s in STATES})
    return canonical, len(maps) // len(stabilizer), orbits


def trace_projections(orbits):
    columns = {s: j for j, orbit in enumerate(orbits) for s in orbit}
    boards = []
    for board in range(1, FULL + 1):
        traces = {}
        for s, column in columns.items():
            trace = s & board
            if trace not in traces:
                traces[trace] = [0] * len(orbits)
            traces[trace][column] += 1
        boards.append((board, traces))
    return boards


def exchange_rows(mu, boards, allow_named_exchanges):
    rows = set()
    for board, traces in boards:
        for trace, hits in traces.items():
            rank = SIZE[trace]
            if not rank:
                continue
            base_free = mu - 4 - SIZE[board] + rank
            if base_free <= 0 and not allow_named_exchanges:
                continue
            missing = board ^ trace
            for i in range(ORDER):
                bit = 1 << i
                if not trace & bit:
                    continue
                smaller = traces[trace ^ bit]
                allowed = missing if allow_named_exchanges else 0
                while True:
                    n_free = base_free + SIZE[allowed]
                    if n_free > 0:
                        row = [n_free * a - (5 - rank) * b for a, b in zip(hits, smaller)]
                        remaining = allowed
                        while remaining:
                            added = remaining & -remaining
                            remaining ^= added
                            replaced = traces[(trace ^ bit) | added]
                            row = [a - b for a, b in zip(row, replaced)]
                        rows.add(tuple(row))
                    if not allowed:
                        break
                    allowed = (allowed - 1) & missing
    return sorted(rows)


def count_labelled_three_covers():
    pairs = [s for s in range(128) if SIZE[s] == 2]
    pair_covers = [sum(1 << j for j, p in enumerate(pairs) if t & p) for t in TRIPLES]
    conflicts = [sum(1 << j for j, u in enumerate(TRIPLES) if t & u == 0) for t in TRIPLES]

    @lru_cache(None)
    def count(available, surviving_pairs):
        if not available:
            return int(not surviving_pairs)
        bit = available & -available
        i = bit.bit_length() - 1
        rest = available ^ bit
        return count(rest, surviving_pairs) + count(rest & ~conflicts[i], surviving_pairs & pair_covers[i])

    return count((1 << 35) - 1, (1 << 21) - 1)


def certify_conflict_game(code, certificate, maps):
    S = {t for j, t in enumerate(TRIPLES) if code & (1 << j)}
    _, _, orbits = orbit_data(S, maps)
    exchange = exchange_rows(8, trace_projections(orbits), False)
    stars = sorted({tuple(sum((s >> i) & 1 for s in orbit) for orbit in orbits)
                    for i in range(7)})
    bad = [j for j, o in enumerate(orbits) if o[0] in S and any((o[0] & t) == 0 for t in S)]
    ncols = len(orbits)
    rows = [list(r) + [0] * len(bad) for r in exchange + stars]
    limits = [0] * len(exchange) + [1] * len(stars)
    scores = [len(o) * int(o[0] in S or (SIZE[o[0]] == 4 and (FULL ^ o[0]) not in S))
              for o in orbits] + [len(orbits[j]) for j in bad]
    for u, j in enumerate(bad):
        scores[j] = 0
        row = [0] * len(scores)
        row[j] = -1
        row[ncols + u] = 1
        rows.append(row)
        limits.append(0)
        cap = [0] * len(scores)
        cap[ncols + u] = 35
        rows.append(cap)
        limits.append(1)
    den, indices, weights = certificate
    check(den > 0 and len(set(indices)) == len(indices) == len(weights), 'den > 0 and len(set(indices)) == len(indices) == len(weights)')
    check(all(0 <= j < len(rows) for j in indices) and min(weights) >= 0, 'all(0 <= j < len(rows) for j in indices) and min(weights) >= 0')
    check(sum(limits[j] * w for j, w in zip(indices, weights)) == den, 'sum(limits[j] * w for j, w in zip(indices, weights)) == den')
    for k, value in enumerate(scores):
        check(sum(rows[j][k] * w for j, w in zip(indices, weights)) >= den * value, 'sum(rows[j][k] * w for j, w in zip(indices, weights)) >= den * value')


def main():
    seeds, certificates = json.loads(decompress(b85decode(b''.join(PACKED.split()))))
    certificate_map = {code: rest for code, *rest in certificates}
    maps = permutations_on_subsets()
    pair_masks = [s for s in range(128) if SIZE[s] == 2]
    verified_seeds = set()
    conflict_games = set()
    total = 0
    largest = 0
    for code in seeds:
        K = {t for j, t in enumerate(TRIPLES) if code & (1 << j)}
        check(K and all(t & u for t in K for u in K), 'K and all(t & u for t in K for u in K)')
        check(not any(all(p & t for t in K) for p in pair_masks), 'not any(all(p & t for t in K) for p in pair_masks)')
        canonical, orbit_size, _ = orbit_data(K, maps)
        check(canonical not in verified_seeds, 'canonical not in verified_seeds')
        verified_seeds.add(canonical)
        total += orbit_size
        transversals = {t for t in TRIPLES if all(t & k for k in K)}
        largest = max(largest, len(transversals))
        extra = sorted(transversals - K)
        for subset in range(1 << len(extra)):
            S = K | {t for j, t in enumerate(extra) if subset & (1 << j)}
            if all(t & u for t in S for u in S):
                continue
            key = min(tuple(sorted(p[t] for t in S)) for p in maps)
            conflict_games.add(sum(1 << j for j, t in enumerate(TRIPLES) if t in key))
    check(len(verified_seeds) == 25 and total == count_labelled_three_covers(), 'len(verified_seeds) == 25 and total == count_labelled_three_covers()')
    check(largest == 14 and len(conflict_games) == 33 and conflict_games == certificate_map.keys(), 'largest == 14 and len(conflict_games) == 33 and conflict_games == certificate_map.keys()')
    for code, certificate in certificate_map.items():
        certify_conflict_game(code, certificate, maps)
    print(f'{total} labelled triple kernels of cover number three; 25 orbits; maximum 14 triple transversals')
    print('33 conflicting trace games; all integer upper-bound certificates are exactly 1 at mu=8')


PACKED = b'''
{Wp48S^xk9=GL@E0stWa761SMbT8$j;CtjW>RkXW;J{!sl21mxj41c+iRu*HpaLu=Z##}Ca<q0BL)1=FNPwra34PV1#>D~1ch~if>Vuq&17w%V
NN1z-@>Am1JB!cs8c70qMT}*PxW}e%tzJrx*3(uiw&09Yg#l#f&VxL=)|S&F??&Rr>lYr)P%X~17)5{&b)@NILhnJ7Gj#Y{DwH(3HYH4goNx>6
#^Gz+VOL`UsF`v3B1<Zp9jgI&<o@;FlGEz*%M#BVGIS4o*?QYv_ftumFJ>DM(;L2BGslb$D3mps?2=+5?C#hNsM+C<66i7`hZTW^nw~y{92IZ1
>3ulK_h2DW?jb>K_okc(H&{5k`e%Jj-z{7TJ9hOdY#=59>pjR52#z+P?R}F)c~D{vru+`xEM%0FvJ#~70W$-`$kLr4-_b%X!x{{Ha0yyv?QmZc
r5;4VoSCl3sPxu|URwv$e#$eqsS40<3@UHxyw~STDBO+D&mxM1O*Mp89vb3K%-g<{%<$5c_YfS6<v*v9gU+xljNz0Aga~U4D#M5B;W9sKLAxIo
c<Nu|f4y563&?2%#GN$cQ6F}kc}W3^9XQTOL6Yc@V7zEK5*nB~A@m5ly+)1L_55HIdbWGjilN4o9lA(Blh+i;Y|Y_c&=ARK<n=f>7V9mahwO4p
$1Y7X9Df6xR8C)!<fvli%kg}q|H-+hqv7xIdxpsF>`)<%PmTHr<*WJOGbzo5T^}Y(LPfDwD1ag57r9|HOd|3ss4Uj$4-%gPTk^9@m++;Uj8_~M
&x83YO1^GB&@xF*k-tbsMz$uJ!UH-V3?;j^<`|t%1{QO03WnBpW4=X5#xQ|~A~OlaMA6BB4~u+7AP6uccRjW=x%tJ1;_|}Qd+Adb5m4|ZVl4HW
heGX8e693VAkR-l_*_QH!-WQ-^4AVTe2Yj61TaChs%T(7VoZbFBjtQVGMqMp(!Sa;5^n^&4%TT+!@0w#+AyXAW|VaRA0S_ia8x)TxNrz0B%;7l
@#~n2+N!<_Q(y(E^o^=|xFE=mrlptyz>{#Zy_8PP8Q2K*f8|q0p}*SouhYOkj1;rcCAjtCmLoD9<&dV(UQ69LM4!+9*d{SeqYR{|fl>Eg+*MW!
qK~$nnQzc+Kv517sJlA&&3_A?CIV0)bVDhu)su;#(L?pN=jRT7SrM-Bn2UFiL|?<C-PZ@X%aKfQRtOT)%D^!nox~Hn^i7MH5z*>+BWrC>RY?OZ
&>R+)N93E6yk|{3JOqFSZ;7F1;kn*5|8@CQ7S>*<zG1dFu_G!tpJdHmfOE8X!UwNjMsMfyhH|`kMTX$%&2vvA=HnWyk~MR*Kp)1B7H(PuRV-W*
x>t#<SFP1x;0_hU5<m$#ntvoUcTOg=uQ%MG*-t0R6nldMnc5G9gf)%~f*V=|t%ZfUg~ah-7Qb8`yRpYi1&j?YK)4*LNn2TK?$(9Y^Z6DHggAJ0
o)ciYoM060jh``DWI~t$g#A0FQ8ZJ%)TJZ&bcEWHS}F%h3b%-tqz%C|hn@GK8<N8u?jZKke5aKAKMzumuICF3NyHirlrm3b25C@Fzw)N!pWf*w
6J1|p1p^DWS3v$~$iKA+qZ_5bNPfB?3Y)#Xs_AteAgL89${*C&2j^huvfGE<r%?+iGuHg3`!P`!!)l>|a|q+7hBi{`xY{wzN%JN@NvX_INmBtn
R$5d-ob{hZ5}vjFNBD-CI&>;14yGSMIjEVKdn2w?_?0!qGtbhpC1p0fte&m4EWz~2qCaF+G2!K!3Hs+v)yx0MLzq^I`BMh~u6$+kjeO06vOxoL
VRdc6wL-my1m5#}?Ov^j7Qde*Gz>56?fhOSgje+$Xb1O!wK#Gj4}2tKfDZZWh_m&p;RL+MVbSyudMJAOXlS&`7)uv5Lxg&k(#A-?V|Rz@2aTua
c-HAtX0eLbUQ<54+0np;T{f*f$QfJ;H^`4eH&aO1QauDJ2c85s(Mx0^nWf>>vGRJ<ssw2k!o7*n3Zj%0|6>|fMB6|g*s7sQ(vQ%^2+dbYk9tAl
ZcvANUmyxLRB0W-K?L=E<kJZT4ro@i+6!Xpx-<>$kNBN-Z9aWvF`zHff4JGud^<#S^y{6|S%CSq8v+~&sui;GBbZ#uPe=QMjSHq+`-lMkxqKN=
&&{_$%7;oYqyO2ToH{-CRCR7-kO~P#zsJ>kx{GYSwvEw`ZFfJ48znAwp(+QY)ICJnwKb6|_G1ijKq}1y{c?*iZuaP(r#M(2Ot;j<LXsCp9v$_M
GvVNcL78xY9u>}&gVKD}i~UBNt3sSUnegyZnq9<A&=8)sYW=2t(xO3oErj+K`m`3ISO*~}HD@9@LRD=Z0xkHrp>@C7wOmi$shCa>Ii~gjt$(Vj
?`!WrOSj;EG%|8gR>-$<TPgu1MP7JVMfYe3D({j)Z|7__k2P>1x(Lp?I49okQZa?!GN$C@=Q7JWSD)Y+h208TgPLctDN5Dmo1nG`Wvqm%UJ$s#
^KaHO<!eF;{6ov71PP;R#CqR-w6roT3S(dAB1(w+-2yBPkK73%Xna{$T)9ES`)XP8irX<U`xH3b6ZFN_%uxI@$j7gwxv4AfoiquTpxRpph>eJo
ShJr=JI?@`HT^Wvk6i@y@`V2b<`Y^a`z=g5jiI|c8nMn<4krk0AbXV5p!fdkzdVN-xcpE_*zvmrLyK%#_9Uj|kP<C7-dmeED|d;4>+}bm$XlZ<
TIi|4$Eg>N&=-GOvjW9<cikJeR@rLbRpq1lVf>QdSL0<}hkd0m4O<nN2~p8eL`G*KA2>;n<j20m=8ZJpd)zP65{;<)yY}CWXl|+ycU;TuxVRlF
q?P;{r*9EQHA^S;`4b*<6O8}@T=O<TQ)fgYB*gHbCC=rn4<)`kBpm_DY#X{zr>UBczy+>U?toadt`y)%4Y2`cL<*npCMrhd_I8W`gXP5r;n3qE
JiET5xM9%g<><MAZfwDDO<iMCa};>e^L1=rN73)>xhXXn<Bo3$&|a#$4TGrc*{~M3bEbN0Ch+F+q&^Byn%d1$4K?YO9=7@emsN?8RGU1AEE}>k
nEs4Z{6D4J73;Q;q(3exsOqJh>HI7t&T}|zv+OM<!1&UU1Lwu0M($<wSq`^u7s%EyI(@@TT?Zk?%u@VdtnxLflKeT)QTFo{^AZ+?{$Nl@Ih@gS
fx;&G{{a=leSiGrT+|CTxzCY<IsWa|rL}p-a|E^lk2{fDF@xMmG1|D`y8Ywt3szBZwbO21VHBw+3s_~k$)+(@LCP^8=l}1{C1E^>FZYeI)oW}O
6lz28?$}H_HKIjDQ}GmRhPcKqSl4~$Zf5cJhZ0FDs3kFGg^~jRDVmx4w-~$JT-q+-RL!)FD}395y0O`YQ%6j-th0wXD7DXA#XS=TJbA;yxLkdc
`L}`(sLUGwNKwzOPv2UcDCFA-P1WD$*AUBL+Oy8}JorgJ1awWY1{*5-N7gP!y0Wtn(s=zEj?r}y5~FMGi@Nc90O6MvqLGV(Yc^=_A*#*l0i4sh
^>!_-SnJnsrJQf|qPNaQ%^CkHuTltBVGCbp2)0~3B57w4CUPhA#%rf&p3>TpVZHFetITQx%#^bb1`FXSnbmuJ-0I=<Y;Ug&JpfC(CRnTUTKniI
dUu%8NTv5c<qSZ`HJs+!Z+`vaD9iqPxZJoW<<&U<8k)M)m)$(Q3}3S$LHmWmkF2zcO_K*3y-Tgy92+|RoScw6kzXB;#KFH($K+85KGohMj-AB&
A#9e;H2M1D<g^P6QZzgc3MJCFMB`2fEoD}b?XC7#F>_XUJ4&trC9@s7ku&P%+s|seuGQ&gk6ei76Muv~^(%=a7|dS&g<j|XR32gWBMCW8$bnK#
;%R$@?=>SDO{pS`QQq+9dD>O$0r|G10~a*jzMxsVZKG?$|8vS4ZyurnDi+CfQs~J)7P^nDl(~stzYkr{WvsOu$G0xldPatVtz-IbzE*WhB-sr#
mozmc<i`w!tez)PSkaL0cvGAqKVMRNiK|_v16l+&4M>f}vpC#uFidL}hP}~6QT;xflcIKp-$1Jed=AmwiD9SVeR)nT@^wwG01tOq=%gU2C#Tf0
c{jx%G<&=b87sBZ8$YA|-IG-iD{pjelCsif`gzi$yS0eGLT>ptcxWb5SCVfom#lr^PpeFKKyd?wI^G7MCydVeD8X%>QRHc0dp6!5&CoMAU^fOx
{P?QjS!}q6`l<SJ`euGV#E|)0zgb%XHvEiz<hDxsxVK0L4z1Uw<UG1ee%#=bWy5T-P0$n`*F={ECOJ@#cT)OQqA=)qQ$(pR+L=>jcSPEHWHgZP
udY1<>*AO?HpeRcd-n`B`2Jlbsz58krP|lw+m1tIk`&;BPgran0})k|bIph5nDPSc{b%>!(nm-Ur}(8h2KSyqV{<QA**kl2xNbw^T+C&l8RlUD
@04UCHvEOkb~1V^6+ZX^xBkL=s)v!R3RYeQx6Y235XRSNd6)*5mSrHT6Gdh59G5<U@d#yD6J@Fnk|N(@--4?N_;EpDoL#q}L%aZA4gq%_RHE)>
FZ`X@qJ*M%1Bnj(4IfNqM-5{vn1nez7<0|~X$6J79);@}P8s-@SvkHiE)qQ02RCzW9m1fJtgWQijgoD>(>)}QvAV5mx{hg4-xO2-M>BJ~5b{bV
5ZCr-WsVa(ILA3C5tq3ov~Up{Oo`07My%En$D!tzh!#d^VH&%*B<Tx0t7F@+wYNIlc}80lrOW^!18H}k8U(NI$T8MJ$iv={N2A0g!IB@5ZN8`V
hY}QqsEg_DkaOR|O@g!lPC+_Oe#TZ#CcB<8RM_I){V&eJLs*p`*>-H$faHUsCEfRMGSinb)axI&*LaG0Y!CdV@OP>poP50_3%B<GRKg-9d>KQs
I>>NSKctL`q`9M{J?5;lRn7Wb_05?to1bTZy4R{^@r2HP4eeCWy>)`m(Zo&=P)j;rtt}d%xN<fmorF4_Qvq{WQKCW1gVVs?{C=wPEMx9ibWHCG
<tuGs4ePxahha&cG>26aYgK747Tt-QP6{-`iTUDgB<>z=W{b`pnNGJf$`|qi74fKY0x5{_s9p$V7!a=U76fx_A%8{v57+nES>2Jml!kdokDX_B
XD7?Ljg&$OwCA0`g^cESlsY}xINf5RK~W_!E1&S%!#DK7u;i0W8LY1&m%;u&H>cVVCA-)b^7hbb3vdj-Tl2>rhe-2P_jH8kr$Ee|3pfa;K0eZ-
>mRl5Zt#@=MuNASC>g05#a?W@j(Fa@u4BKLzS1s<-%V2S604>%x4BoDNajz{1DOb_IVQAm{6p0Ms_0LMf4oK+8k17$3)TUxuL)TGty~Ew!iPN-
FczP1Br=*d#S_kS4K?Va5LY_4R%7dQaQ`hDnk%gve78&mJ4TU*&kt_fB?!$iJP41Wrmq;`y=w5EO=Rc<P~3yD-F1jR`5}e0^&%&#A=wq$_&_9R
L>U)WlDh=X-mLY-4?6iU`W4LK)Nw6NCT`8@%I~xLxkz7c5YU78e2iFN*vUO!2zb2<K<aPwDd>W?NTbPtZn20%zpznt$_EW?%wPgtC?e1pVg>O{
(9vQj(sN=l&MAS%l{P?%q}Um8%1VyK7q3y&A!zt}1C@1|ET$<{C5MimTF^Yi4${py!WW+@GorMd-Pep~U7Prf>Y3gutkMZI%z(a5p(KJA)&?Hh
ye=B6&XE6E?VjnaU%>NLP9q>A&f@Zx2sxBZg{ww68h2D63<DsG*d@Hsz-DdfGDE3ZOh6d*ctP1v_BG&S#7xh|kW*Q~M@HjIH~E=q-*TxdT`sOg
oW()}<zFxosBcng1o%DP>z_glEvM;nQ&b}ZG(Zb8voR&}bVC+pKh!mpF$)qh9ZT?#dg5DvUl*Iztn;__%q`c+3Av|+uEiKK*v0#f*H*~MSynKL
EhGbku)BXZzj0xzN3MO6048kbMkDwk9m*6+VdLFge)u3rgp(9gevE`fH|BH!HeajDUFR@{P0W+-4w~9gl_4q=xww3RJ2s1^)P^Fhy<_ZuHqmo%
L}3(H>HyrykjRT~sS@syPAWD-xKF&cY!xE?CECs!-_9`1V*<Oi+(&wAWJ+yNCR#DLy}6c+>~V*Qhrc!Ii7*j;iRh*%VJR8goClbW%N=y|HFWu6
aE6H#*5|J^?jh`Txe(6C?bZ!a8@5QyPl9An9(3r&pX(>OqS#yhM{$SvtN7=N{@=9P$SPcHZxOB5AE?&Uro(X-)%6kF`R_k6IpEgS_Qj&j?AHf1
XHj`gHo?jDx3aMw>Nh<C*RY2sJ!HyP8Q{GE=oMTCv6SR+Tw|?2*JL2uWzAT1huDfh@>ULZeu~0_*!Qr)9TMQGhDBEct#dGfRxE}sF~qe@;*`5E
V+E5|b4PZK)2M0@<F@o2V_MM<e=L#LW##|+F6dp*wwsH%uwT(6h3IBJ(pZxi`|B-MAglP#X9E<bOygioJZL>T%K6<SQ-2KvlWMt~D3BZ;bv{-b
nR4w~Rjsw$iK6qHNk$;a7ExCnD@UWj#gOyp;HJDhEL_pK>Qt;Y-P3{GAUnn<hG7K0%oa!f&OqNWl~>Em*yE}B0|kIymJyW}f@)@@4VckXa~f4R
cn90<g>=O9`Uo3i!lLSx4X(Y6T|xC`Pm2a>;w~ii@KOhFr=*pygSrZ*>KWSqmmc|M#JrlBhb{)5(8u>&u6Q_gY<4}a_pAuamKGZ|f)=*+5CL%!
;>QSh?`1Hz%_ucf>V5j65L}9I*>l=Rm^1c<N?_(SVTs5J7D7DOHFA}|!t<J_c$Dz45~0g1JSUI<&%*0Rsi5x1;{Yd!u`%=&KXZ0Lz602-;$|PO
)J~d{oo=S}H*JXjEX$g`s0+?NNToO#G?3M$W`nB@GYv%1K;16mcHcjNOZ@go0Z02$6g|5^mCnuVzsMq9IR_1f{^7(}>;K(Y0QfK63dnlWcvinP
aS*f~aR<5uLWw;D$$Hlutb1)2lCR<qR|*pqt)UaS;i{fuOJS1Dk!N?ymYZ;fWW&f{fRY>Qexa{eKVM#Kh3%~B2mFm=SPj#lIi2dKm~tp(I4579
Ur)D5F`81(+AdINT5@LaRGcUSa_7m+-X=Asxwwfpe)^RBJTd2p1oAJb7b$^<z5}!pdKJJr<Da?S3p-BgEa9?jO^%rRu6(6Iejm46^pd}^rIeik
pBLjm9WUE`NbV+(b)*b>bZSeb@9<$~QkG%~ndF~A7PV-8cS<z{bE|x3FLAgBW*{5xkfx~$t)}o$&s4+Uk_yh|q^UH>Fx?H`UgcxDTh!CChd}li
j(y04+i&&e>5}Bpfj8_(yHhqekkvbVp$PT}v9s(4&#(3!KB7?oY&UCvgPJUsg@<jDk`19K+sxnqLt8f6?=qc@U08)Wm{hWb@b;Qku3DlpM++Az
3yw9a@16jHuVOCcnA1Mao~6^X#dc)6{-zAc<)+@zZdikF$!!IY^NivWs_=N>l>+eeeT~*J=#tW_DLz>=XIYIkPg<)yf{wc2-yu0>#weuXH^tkk
dI^ea7{5M%ga$m?Jzg-z3uBD4A6u$a2%3&_L8)~cY@>IdYE|B9LAQ6xFT?yTFfW=y|2}UrnlOh#Ep#N+RolxA(!(%nLVQSxFGs6-A<lV$BfBsv
VvIu4&>*VMTln*yNaXrXejs=gKI{tME4tQ4*k?J+RbLZ6fj3~93@jzPnA#NwYeEv0yi%cK0%I3Oec_GZbcC)V%racQ-g^3(w3J7_K_*7y^e8H1
|8^EMP)sbpDq)$jn<%H%?cE?F$nb#H;y%1~+oIi5bwZz34iUfcayer#%_;fdVw=aAAh!sCz``NmoHkrF@1_r%Z-a=CMJL`<izo_FD>rdGj`?d8
xhp9pltiOS`}_Omg2}cj_pg4QEn_)mV-^l~-kWCLB`|uIE+Ia<YSQjHIlhhWEueLRiba#^q&+IE>+{&jT;G_#jV8oAx>%_5$Bc66*USrwff3VR
hO_<%1IQ)_>c*tr?!q<?wkgEy#?{RUhLdZuv)8#QZ}gZp+Mb6CF3h#-tcy&aSTz}Zq1Y08X#O%6S4a(J2{5ZbDu)MsE#+G3SaBz#6+5flcP$OB
q)fRDTA)Y!Jp&xUe2ulyH~K|6n^hv2Di)KN*jAJe!af5WX%<ceydRcCtR{u!Z;|P%Jr>|d<<&b+CR`%Ct)&Sg`7T!DnUlau$9DQ}eZsr6@6VAa
M%_!zg-8P?{<yI_yCP)FOPkRv0Dx~n7^37w$Z_z<j%hNy_h6<xdWuYCHEF#eUayp=Pl~_5@txU+`fCFY$IIivvAesf2<i@XPobC77>icX7BDJ(
n0Mnpt38p-<h`G@nZA3GlxlL@13Sf*N=6<ihFPGrY1EUA@!uTGZvXZd&#G&fr92mqJcun8Du{e-R>*F!W&QfAFFY-NO8o+_?|N;5TJ&O32P+zK
3nC_qbRwtBxi>M0paDtY{Q=yJB*vqG=f(T}iQSWszc68=w!5_s`Cl;!P^rspiRP+1nO7Vm1Rq0jJB>%&Fh!%&i!>`?M}!}|ao8~&1QR_rK5Q{O
4Q&GMf}A<do?f>cZ=L#Zm0dO*;&(Vvoe6aizbM-eCN-S(6q2a2>bEgIDh*i+II=IA^`EHZ-pASqE13T8!46^EF(bx_#7)Zw(;R}&%D0bMhRm*J
tbvOrvWj9H7mJYrZW}l}f2=AcFSsgRkc=&vw;n%+CJcay7CcCOgm^ebvRw$a2EQ=x0MB%%bbeuR>sT=qdI7+%Yl4-yo}E9#1dL|RuULHvDzq~t
#^@VuC-HsSB*RJ}${1CZG5Jd%d6ifLg}!csKlR$cN)#LxA;P*uBS_V+;{+NP)|RzpT0#-Gdm_{pQ38fVVysRH*<E@B+S@mW2G{w_p*RKa*V!>4
djf*ik8^qaOCAT%i@KlOi|Fj77}ZT<u#PL#_{IVfF0wPEAN67(DdLG19It5L)pO?7Ih#L%l+!IsXXeK0MOniTg}@rcI#)e5_MpwY8Stey8y|K!
kXk}zYzZ!KADauGJ$I>}vvE}>ux0?PoFeDKufc)x<>9<yT*YcT0>wMU8EpV`i(epO9?^0FhVDL{ZEfuZitCFC#kYV}AU9Aki^U}|BF!Bq7K+ef
n@B*do3op>U+uD4VmcI}lNoeu{D{xTv(~R{8^O6Qv0ay@vcRqMWEUR|^4G=~Wyv5yZCZyvpm@dHjGC~~T>2)*+j7wmG;*R1(G-H5EiU%xR~CGA
KCPTgAI1?1!W^b6Dl+4PZ|G#;(ICGB-l3=96Jd|D=7qqFw1AW&cAryE+}qXFlu65m_(w--Oyf6E3X{4$%#X39qG;}>I6G*y$TgiG5ybdHTP3Js
Fgy{V`CJT~O+=!%8g*SaNaUYJ*@NO&3Js@-{DC)Erv}IRjcB12NaB7pgJ~jW2q7#ko;1h=dh{rX+k;Ktsj2?J`LP-Mo*2A=Nf-5{gwBlu9vwpQ
)z48TUv`EWc#}Ag$b*!d>Wef9#ePGtZOvnE$C*sr*LFvZHar78;hyA`yR~<^4{6S5CR-I{Q&Jm$)oaR_Ei-;L@Z3=oacmSWtN4jUrJ7vZ0ZdIR
2X9-H`_G^yw9WJD2Hk=uSx7AWZjw++vYd<72cH3#P`fhK(BSFw^MMnXycW$YrM!qJ4Bth?Q%lzjp7!C__TUu+V}R^xl5ljFkUk00vt((+eUPp_
NNTj)>l(D<{1*&T9nJ(Gi7F>fhq|e!T$`3y@zoLlnkyG;oB-#jjEpaOTefX6$T(1wU~^K=>oMG|G-eJ7rcsD_Jp><~P>cnnMuqz=vDYLWeY#uy
967`T=ZE?f3Z0{grL`LpxLn^78}*>BR@KL!)Kx{nibHi5yTUr&{vJl{l)ze}Zrp6^^*n8h(Ifzhq@{acVK~cHQ3!{vkKXuVZiWQ4D7g$?C-i{c
ms=@iT@cY}9NbU&Y4l27ErNhUk;$(71}G}bHE#bYRbIkuIz&4wj6cyBuFR7soKSik5}j{T=T4qUA+V|1i9dt+<J2e8=;+U!B-xL;GK9Jw@_-5!
o`&q@tap(hKtiGNDzhzCUL+$TT;R1ASfA!CE4oyz9}u|)W02z$DH8ehykpQM0QLbT>egmF2T{#A#Rn%`ecet90?-7P$(q<JXnqvmlp6~Lk;k0d
h9Q(9>C~{Z(Md_`Eg#FULxUN=?D2FIBWv5SPfn6}BS$r372a@;8Nrq%7%VK2H&voWU<zOKT!W!3@J9?YQO&hIn0@@1{L**ZGcBKy%^N6~K)PyD
POZoU{%()Kz8`s&h*TTokLXZ^Vt7=_j(54wrE&6B7@7=Oxi70gO<)a&aS2xMLf&5eW-`_V>vZk?f^ozuUPN4+GbbXaIdxh4NkmDY;B^I&Q@;3{
ST9St;+}%OsW>VXO)1GqXYXUUV(GXXPg>^@Sr4zCd%=7uD=ulqCctpFQz(nya1*v($ioGaHszL7P~U^l^2Yf>`6iQgsFq<fDA0=yF5QIdd@s&>
0bBxhEZd<Bx~Wh-;C6q|PBo6sQivwKlx$nrTXG7hAN;-AOa8_e$ubtSNJt)r2O(;F|F(8KP|_EqYPJB=6@tT^=iV|`bi)9<v*n?<eW1x#^AYXf
yg|depjO7DrV)bj+N8(T4Q8c^0s>Rr8Jd=~va{-ucY^Plj}=$72)qOeYVG8fi>J)<Tmq$~uZK@Y#38m3YRZ&tNyfB1jo#@6oo2kicB@Y*(8FEn
IEdb#)=fXmicmbB=^lMO`0o~O4luuULtk-y+s-*iT-7yVYnSQ`au<>zY_d0hwTg{;x<7r8s+*G6UMs;?Vbarhh@^PQWqAB7#w|J5;o*HFkUSKR
)^0H_7bNS3rDNi%kls_|5K)?+{LOSWE4USO`3kJN4PM5|GZ>IBmMo&yb7Kp}3i!n4`SE#J>t?d=_3>eV1P3tO9`ei_;1dxtEY!yB3ynrJ9ag>@
d7*Jdxx?3oBb0E|A#w9>4O%=ZQ1NfCud-<7K;a$B$cImKar&=Q`oo$2p;x2QcKR|jUtIfFpN)3K0uFjRPj<Q*d%TG}tPn_LoGo=O1QmL;e(FZx
Ef7el#r!$RNK3lTQ%&CQ<*>LxFy{|@a5)Nqx+3(&g_^6v5k)5=_5^qmJC!kd5dVp~0}YDgRbe?n62PwsrpWgKf&-I>&#;)?26`~Ln90cdJwr{t
n<LS|Ii}uW8lWnc$yt3Llg)8{10kli4~As3RXvwKaFCv9+D3lPmi(4%8#5)1vGtB4^{;J7EPSx|{<_<*CCV0-Ks!-2h3})h%eI=_P8#xZIn}-k
9P6WEU)x>%x&>C#9}p_32?c|Q3G3i@)>QJhwHbys!$@!8wC#Y{o?Et`EV2^DZ5`2Hm0-TTc~41}II8au%kE<Pe%oHSMa?b@>j|V5!6SoM631no
5G#yUNThLj+pSTh<=0c45=P)AP$gC~I!@FH3sDCq+ukR2Hdz<6g3v`>{BXo|*qTcjQge>1C~-b_rC|BoG7Chc!Xa2xY-Y5}7AzVC>uTJ3*Olj!
sqm3Wfac&!7qr=nKosq?scbX$C$kQZ(LsneI59opD-W{jif~dHfxLj|Uy?Gzp0U{1Lm<6Y>{w$tb{v1_X$|0vj<e5zTo<DMUn7!+oQZt=P2V1a
Fn<TB={T*?c@iYL9SX*mat@Dv@=c}f=DoTxi0vqXB-RVE0e*ti!%K{IvKWKZM$KfVF2hdi)`9mDPV^<sN)2G_N!B>5j+?}-#EbfusIGIn@6e;>
-ASCbM3a|3;=P8+9tQ#~Q=`P~OE>7+A*+ubd>C;;!k3Mk8h&z%vA7ODOIE2v%luJ#UTN<Jin0~4&yjzN0G(%&v7|n^30j$7n(8=Kqkgl|_ImBh
MDuddnrsaf@cwt<c5CJnzBG94(N?!cvIm;pP!H}l5l^}O3oef-q`}X;f$SKT*HpchbhSqNQu4ZYj1wMT>e#GFKjYRtZlhXJZ?(>!VYdl4E!r0W
L<1&yeT${1S4gi}@`zc_(emULrA+#AE5$a$thwGJmcw{DO>=K?w4RsV1-0RIaT7CRJ0sf&1!+vn=Kx%wLSJowC7Gi0h@w5rgFMG*4vLU`k!_gr
QQ(rvdeL@lVEHZ-GRm+9d)MYI@JMEIl}5l+m2r19rA<UrtMssi-n9*ItV$DF2LDsxxj_h1$N)v)6eo7WTZu`Odu#AO?-LQ;&W<ej>Yhdp`P3~>
hHFV(B6~kzF;NZy^|ZCzK;&AZz`ib(3!;NkYzwC!ssphW#cRKs0@;eeC7lHiz%C8j;_l_$FF3*+m2|y7SGb&pg)B$c$_!2UnD<)XVGy%{dKXz|
lIHz46drT*e?G{j>M8|7$IXU`6<qly5NagK&vzZILSkZ4iHGEq=SUYX;ds5OyIj1UOi1xW5l-OIC9GR{kQ@E=hRe|WiIrr;2_K_4|FqH+W-Ch2
4vv_>Q1UHjch})wh*&$Cbp(=}ro!?3e}N@|wfD(XtnIc0o}!!386vV)H6@yW;-t%N2vJ#saFiKEW2r&{Nedf}Sgo6qiN_P3A7f>zU_GzD_KFlC
AX@3!;_%~6-Gh9O0hRv~8o(wldZH|LI^<RcX?-C1o%kXk{e0O3w>WW>P=bCCELGB@Ojfnqt^1a-L*w_jD_dYRM>gkh*JSofu3OEDPnjA|(CzO_
82>;pxkxY)QeIOAsa<Su)qhj!2EQFF6C^T0b9-dk);h=c1_)Y_95h3^0@;lD$3af;V^<NCN7pM`C38D7Y5mQr571|9PIi<JOPjJMnz(hkJqg0C
j|$TCJ7a^Tp=1Y#O~OSc8xE|?U0?@-s+NG(LG<=`*E8yO3-jE2TCMgrxS&J#`^)bQlz*>uZjS>vM~o|sv{O;hcp>A6r$4l_T$pw~Pp}<-)%@P)
XSz*F(l!i2&FpD{ro3qBQ)`jl`KL(^HkS>Doj}qNKa*|CTIaUT#0pV|7d<yy0&7(Aobon3-RiZ8h->lZ7~^fMJO5)Q2dCe&CXh}j)=&%lFH~;Y
q#z0<A-TVEbrW>Pp5Gp_P;laQ@vTZJQ#0B8xM61;b%4Oxo`9DTHjQYWie0cau+awtL6)n$1Wa^EaK`R1WP+Zz!l+Vt4}3jgq3-Xfx=Mqb>=q6?
2!IhnF%x$-9wbKe>rv3*F77iZ?(n!obTx$~YD0V$b{5gR14nd?g$@Uw6qTK#_q^+&Kw&B#T0|sg(I`2~<FPRSw+x;k7LI=sPpBp}3r9C28GUE6
8zoA0RfLw6=%R70R0b)MVZCk;m*w_|pd>O{#yHLG&l0VkOk)>TwYdRAy;;1?GD`;&<KAB2#tJR=ZEc$1=Z{MWT6Z!x5k`qi+%b`kVnR`2<6?z{
r9bk!FSIF%PgZ1%Mjb0rslK-iJZ_=e)7sHB<bg+ZVZ@xl6m|{{Xo#-Pz6)!qK3}{MsGr3WzGE4k+e^*)m)Wfn#|#uHTDRS6nBlM8FA1@YXFPZg
V^GIOx=tL#qWUi%h02F{+=Cas8&HUoqmRok|94p)rouO8$kb&#K0nag`_^9Dz#iuJRIK9%cUE^P=z|CB=fS+B_4y9f(k83{#dGb`jqJY>-vq8f
HYjw@_Bt=s4;E2YuB9KJYaIF?e-N+LLI20f4ANz{B5qoJ9N88b^S9H5>n#KMi2r+!pV{Zv&~#erB}seC4!ayKU2^=9jt$bQK<McNA3FPHAn?vg
#r943No24JQ~$|0Lr7tbA{~4E$l;C!bW{~?6$s?!^0*mXl*B#$wn5)DRP_s10uU#_ibr~URxh{<bp&^3n$P>tl5GX!`OcnP**jI`p_+0S)|7Fq
NS&s2twtf;;r5>wM#9q6eoq&C?p1x2a|}}w6364(Qd_cCH7S=rBV{wR!z0XgK%WH>tweBB`1d&}ngymp6IhK=2M7{HRenrNz%=w$)1Mo^W?`HI
kC7YOjsrk?oq3R|&OduXy5Ye`)z!y<Kh&s;d6$(7@r4JdG@w|c68duf;r=5x{ut)})47Ss&bFD*_cSaFMmRXD2s~qfNaNmHs0j}W?V)YDvV=(g
&m`u9oVrEY6N5TH^pWtL<oJTPY_JV}92uH4Mx%w%+S%?iWjOv88A6P%{bu|I^uvf`If85wre3xy7ovS-ocN@$%07fCvI#L^+$x&v;g_9S4h-aM
pA|!&Wmp0ei8a>JlDL!R_UD{{gmVA){B{%3|Akeatd@44(Zdxt)C3v}dz@>8RM2yyd1cew+JpS#IQT;J?4l?+GaOC0M<g}BbKI~o9QWyy>MPmy
Wa8(4sP@b#yasyi?`oDdC-Wi;w^SmEF+t75hqMK{_YF@Ewt)0&7gg<}&H7}Ic5^^>4GzJ?-WzP_B1@2I-k5(fEe$f>wg;zmr(dR_ggpqu_!;b7
mYBvT3b^4zY>CP2xxe8URaIF(Q<3E0uo1U8FMsUJqGR;@i5r5nHZpgU99w-E5|)iF%D96Xmxn&U-_BMvc`B5q*KbKnu0*37(L^7N>GFW51Lm3J
95I#Ed}JIVcPDQvs5GC`8yI^YA^aK|ImLi`wPeROG$>S~eYrzc_2bmEc^`n#Jw~d6I-=6BoHtv?LocWc?s~e&v6@8GC62ir5Fp~eNUx0V!KYrK
?(xVmAaMnR;QYXTDya9wMB`Qgs4wQD3@xjAU{U30sh}_2%XZs&Ce??PFiZ|OKP=F+qOUn3r$JolB$B<s@Y*ShMiTvFxWeq@>Q(lL?GQR3WD31Z
_cr?iTgp!6nk!PkPi};cn3*nEIbnTEJP$R%!K?+Iw+Oqgkm(TTQ330+{@0!ZAag7E%WLlfCkW1#2`;buESj5x8>iu@+g+2Q!T&ndnksUNl`(4=
q#_^;GXuv)ZAdoZtYxgthNB9Q+uYg}REv&!Q#mIu;q1@yk&fu8(1X3Dv_K<moc|K@X<sn%S${d+#xDXDy5rH@>Z~kC(cdWJ06DJNtkSq?81bCd
<Ew3;?t44i{Z8x2y~LK`uLPtCvnr4});$HGB25MRz|JswEY`YgAHPqi)%j&pPk2SFTkJH2v=`Dk`+1jyLx%gJW^LdRbpCa<(Xmt}td9*LV0&E2
y{d%*M(7W4T30T@=^90Tj%9r1azK^avn{4fTklSv#QuhRkH1q<CHlf&vgp$v=&65L%$YQ-vIa$Lyi&Q^skTE^YBJ7-ZQ;H>zeeHZ-9R3e4s{XV
foN!BKu{up$^vEZ)=<PsQ>#8oNv3%{8`<XfRXwDcGTQPX?I@tH5`s4<U<{svE(~zw0yAF6SAYv97EdImwRM>#sL>M$1p^YC8*1zqu)xe^a0EM`
6fx+0FPk}788S|`G(jC`7NIF8a@EvcH^-6?($M7K{>tg3X5HY3<Cb}u`*B53N7yG9Ke+wnU|L84V&c~QXPt%Mk#I3YvPN=<J5M8@KY}WInTMPZ
=kfnWh4)VJ7;S+k#8L@}q%U&wF(sqd2=nto8b5LZhe|4e+>!X#GekWqOFhFzC-*=Xt_QpXM*0rL&wl&cVOw$ltTX4v_vQTIMH_`=x8H7jz7$<T
fo`I!%Z=Q|k|J;K#~(}LX2;tNU%Tf9*N|b~4_4G_b|)a~6mms|rYI+tGPXsvIh%bK*U1p9cdApvT+W)ST6?eK!t#$#2x#Iz>Af1wiH{)Kn0z}A
cUB8*(bieVMRKji2#4H9FNS8TXzh3_xt#hx&tiodLJ?@ze>1P2#<-k9H?n9apAZ_lTOjXvtUQ-F4w6}JSE~7@@z9;S-{ap>bxyVa8Z$6%EhJfz
#O$#z=yu~h3SP7W?{KDS#%($oDDd<e&gWm5pb+s911Ko0rp&g4jz}X<?1C>WL-q@CNfFk5ZpRb@KS4d(2@L$Zwig3A?+{xCvK#<gt6^2F2`OvJ
x>ymtp7Z}6s_=iL-4IGh7>3&Ra#tMXQ29`QRlAD2blBDFWKs&3#-xgfRt`dYiuP`@5*|bKHb1zA_i43dU}_X=A$u2%@p<nt#puDnmRa4+s6o>Y
%EYu|oNssA^$E*QWpx8Se2Awzvem?RQXhZ8($`e>tOiCLPTpkSq+|z69tD{w*{%-!1Fi!Lo%eCOHs8p&?RlS`ZLYzy%2bK#bJO{)|4&G{Txpvi
J|wb~b?`PuuIueXD{`^b21XJ}fh9g*5KX=v{}p+}VrS1D{4e#T2o<&ku^qn-;&_;89ADOP#0+Zz&b9U{E<*DAon@QO#@t!;hf${It`W@{nEDJr
<`$$J@5FAUap|ZULZo{m@6u?MdW4LAb#}2nkYH$}$aVF_W6alkjIeI-B8cM$f_;+O98B;#l(IU7iRqHM{7*=t1qs~^0UIQwCE6B6Qb;*}rj6y5
Zq}}aRa7Zmjj(KHC4C@*5SofvN}<nNPp#BktD{u;_8lp+(EM8czwE8A()Mtfi=j4kpROmDoB_x7!c%1)P6CI4LH18E72t+<eNj;LO&+M!t72P)
^aSZ}%cCve`cXCu34?8r@07*(TX^wA026ZRM;zvbzx}{NgPKJ)zKO+E>92Gs=Gmg>%F;RA^1R>6H7d0BUyLp$UyPNRt-fHxNd+Tj+2ph<&Sqka
w($)zb(|=?uF$5Hl5tt?DaOZ?qNBVU;j;UiY^G!4x2+A&G0-ImpxIN7aJB^*L12xG!ibAlWj&dAC;CY~kXojXB=+tF9gvIRC9&YejkzZv`OQgJ
Dl4l%^9Hc#!|o%Sy!Y~_r5o6KfXD*YIaXXE-(+;8HpvlO#TN#FjW_10$emo0X95c?`9E4XTg0XVS6^52KVozTRwTCd%Nh>6Cs?S~jK{p|WP)Tu
7OpI{xrs9LQt(+@qHhE44)>%S^H#wzO4<xf`%)4cf5trHfF>Q2956HWyrc758G;r~ple^wa*GNuv4BYkzRg%H&L2*vx`gWG)D<7%cN0@|_n}`<
e9WRwp!@(R1g%1xgiwrR)O>!dP<R(l{>7EdJ)Lfr(Ed5^l`EkJ=yVg_{E=C3GZNe`lmTJ;g3*a?k4tw>Ti{UToHEWBVN)v0E@g8Fni>7BRcB^d
;xmqye*dg>v6?xK+6;R9B~@I~fVc0rN>0x3Vf6B+YlD(7pH<{Zt-qZW^c?smr0!GwFQUMgAs}i?huCm#+>j3}au($-CX6A8Q!OvFooh-dKQY|k
i`cxZup@u*<g&a}((xGvK9_*vsgov4V2U1$1YVVD+$7pk!*ok{W{)=YhhiCSGoyX-FORJu=hHoGz*&%Ui{949;5nZv{5F%ms=4yhcb`X?I)Qop
9{Q5`zNgg2@|Fec<LWO>kE!z;s?@zy<HM-2@y*NV$8JpHS^5nYqlgwm&uxFw_j>ch9q85!0`?N9!gb$n=B_?^60}ALy(kpB*|SDXtfS~`Ywc^G
c8{CdYHEQF8`F_4hx|Gcu*zZK&>N5sj%GhdimxN5>~tb6Twke@J)PGR!;h`BhW`1MsyBZ!-=qa5iJ!gH!-Fw9M{?m>0YqBk{wTft26^>}vnG`+
KpNQy>ZJb!I7UURBx^JtlKemr;(=l-35E+yVqcq;NE3sq0~M20xKWShVvw=yW{Uv=2$v*)ly)<?m+mTlueAfq`;Gp!;MVj;^cT|3c4*pNDYQw2
?{=H#jf3{}XaF1&<LDEcrdFVIL}Z>ossI20O~*{*Gi<(m00D+-<@W&q>ZuQqvBYQl0ssI200dcD
'''

if __name__ == '__main__':
    main()
