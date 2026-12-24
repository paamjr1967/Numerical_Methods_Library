"""Translated from specfunc/gamma/gamma.c of the GNU Scientific Library 2.9.
Copyright (C) 2026 Patrick Alken
GNU General Public License, version 3 or later.
"""
from ..._rt import _Struct, _ceil, _exp, _fdiv, _floor, _i32, _inf, _int, _log, _nan, _pow, _sqrt
from ..._types import gsl_dd, gsl_sf_result_struct

class cheb_series_struct(_Struct):
    __slots__ = ('c', 'order', 'a', 'b', 'order_sp')

    def __init__(self, c=None, order=0, a=0.0, b=0.0, order_sp=0):
        self.c = c
        self.order = order
        self.a = a
        self.b = b
        self.order_sp = order_sp

    def copy(self):
        return cheb_series_struct(self.c, self.order, self.a, self.b, self.order_sp)
_gamma_stirling_delta_c = [0.08333333333333333, -0.002777777777777778, 0.0007936507936507937, -0.0005952380952380953, 0.0008417508417508417, -0.0019175269175269176, 0.00641025641025641, -0.029550653594771242, 0.17964437236883057, -1.3924322169059011, 13.402864044168393]
_gamma1p_H_num = [0.1999708697639887, 0.06893453534847252, 0.00044780262376513234, 0.0011880463370853996, -0.00010382518859652589, 2.1913973239773272e-05, -8.79344265829672e-06, -7.189023317618557e-07, 7.462541605255994e-08, -4.087920606579696e-09, -3.0616099707490186e-11]
_gamma1p_H_den = [2.0, -0.010475694402387846, -0.0026019107670532705, -0.00023141923498623592, -7.595475649061585e-05, 6.779621214871687e-06, -5.341657270590181e-05, 4.831499452076937e-06, 4.707976830329099e-07, -7.345145984592103e-08, 2.5236078802005865e-09]
_lngamma1p_near0_P = [-0.40068563438653143, -1.331735474977809, -1.7317839983677255, -1.1101413603861376, -0.3615451242244997, -0.054715760099736194, -0.002834632275368716, -1.4216517515929312e-06]
_lngamma1p_near0_Q = [1.0, 3.9989361881136944, 6.504934567870273, 5.516762311710083, 2.5936645483667635, 0.6609582727048722, 0.08168770224281724, 0.0035683051537767777]
_lngamma1p_near1_y_P = [-0.06735230105319809, -0.09192223417832407, -0.046406838296033974, -0.010577524223260432, -0.0010489596561228218, -3.409145672888354e-05, -1.432184551033521e-08]
_lngamma1p_near1_y_Q = [1.0, 1.6703667261085602, 1.0897739752584232, 0.3498007478244577, 0.05693968635483895, 0.004303059701513149, 0.00011127415620254067]
_gammastar_mid1_e_coef = [2.1866867800256906, -0.07013869256961336, 0.025998439383091647, -0.009558620670091954, 0.003499245449414225, -0.0012789086323965455, 0.0004674617312361324, -0.0001710631624987272, 6.270876772690215e-05, -2.3034684804521053e-05, 8.479166117853734e-06, -3.127694049473783e-06, 1.155981962090225e-06, -4.280315040887568e-07, 1.587582122076982e-07, -5.897542969353828e-08, 2.1939289563040143e-08, -8.17216717354249e-09, 3.0476623249353994e-09, -1.1378052825593453e-09, 4.252082431145215e-10, -1.5904986713087842e-10, 5.954315283179392e-11, -2.23084538952568e-11, 8.364141595775562e-12, -3.138088601191736e-12, 1.1780964110352751e-12, -4.4253753399358617e-13, 1.663246422352325e-13, -6.254395947917067e-14, 2.3530050250237558e-14, -8.856388494631339e-15, 3.3348434830527092e-15, -1.2562291259926429e-15, 4.733989874623061e-16, -1.7846048437995151e-16, 6.72984370866481e-17, -2.5386835047367166e-17, 9.579566819709661e-18]
_gammastar_mid1_e_coef_cs = cheb_series_struct((_gammastar_mid1_e_coef, 0), 38, 0.4, 2.0, 38)
_gammastar_mid2_e_coef = [2.0297116120030907, -0.014253488001286228, 0.006831202492875235, -0.0032709204776182016, 0.0015647915564168538, -0.0007479531994260011, 0.00035722527998447687, -0.00017048204797714004, 8.130232913782237e-05, -3.874667605252051e-05, 1.8454074300105215e-05, -8.784063282676992e-06, 4.178907340023352e-06, -1.987066573049514e-06, 9.44413674298274e-07, -4.4867252984479654e-07, 2.1307406764589015e-07, -1.011536245333627e-07, 4.8006177756260125e-08, -2.277676073763701e-08, 1.080387324005711e-08, -5.1235671992136096e-09, 2.4293091460058826e-09, -1.151653145831407e-09, 5.458830115966488e-10, -2.587176631528565e-10, 1.2260554912364736e-10, -5.8097834427291405e-11, 2.752853415130225e-11, -1.3043269444346002e-11, 6.179828003196382e-12, -2.9279158032542763e-12, 1.3871973279461466e-12, -6.572340433900617e-13, 3.11392548343353e-13, -1.4753888830215078e-13, 6.990661673217008e-14, -3.31242862593365e-14, 1.5696176526429806e-14, -7.438110591372988e-15, 3.5249650658419188e-15, -1.6705988604277904e-15, 7.918013266505275e-16, -3.7530835286851926e-16, 1.7790545881709922e-16, -8.433740846689963e-17]
_gammastar_mid2_e_coef_cs = cheb_series_struct((_gammastar_mid2_e_coef, 0), 45, 2.0, 16.0, 45)
fact_mant = [0.5, 0.5, 0.5, 0.75, 0.75, 0.9375, 0.703125, 0.615234375, 0.615234375, 0.692138671875, 0.86517333984375, 0.5948066711425781, 0.8922100067138672, 0.7249206304550171, 0.63430555164814, 0.5946614546701312, 0.5946614546701312, 0.6318277955870144, 0.7108062700353912, 0.8440824456670271, 0.5275515285418919, 0.6924113812112331, 0.9520656491654456, 0.684297185337664, 0.513222889003248, 0.801910764067575, 0.6515524958049047, 0.5497474183353883, 0.9620579820869296, 0.8718650462662799, 0.8173734808746375, 0.791830559597305, 0.791830559597305, 0.8165752645847207, 0.8676112186212659, 0.9489497703670096, 0.5337842458314429, 0.6171880342426058, 0.7329107906630944, 0.8932350261206463, 0.5582718913254039, 0.7152858607606738, 0.9388126922483844, 0.6307647776043832, 0.867301569206027, 0.6098214158479877, 0.8766182852814823, 0.6437665532535886, 0.9656498298803828, 0.7393256510021681, 0.5775981648454438, 0.9205470752224261, 0.7479444986182212, 0.6193915379182144, 0.5226116101184934, 0.8982387048911606, 0.7859588667797656, 0.6999946157257286, 0.6343701205014416, 0.5848099548372665, 0.5482593326599373, 0.5225596764415028, 0.5062296865527058, 0.9966396954006396, 0.9966396954006396, 0.5061060953206373, 0.5219219107994072, 0.5463870003681294, 0.5805361878911375, 0.6258905775701326, 0.6845678192173326, 0.7594424244442283, 0.8543727274997568, 0.9745188923044101, 0.5633937346134871, 0.6602270327501802, 0.784019601390839, 0.9432735829233532, 0.5748073395939183, 0.709527809811243, 0.8869097622640537, 0.5612475839327214, 0.7190984669137994, 0.9325808242788336, 0.6120061659329845, 0.812820689129745, 0.5461139005090475, 0.7423735835044865, 0.5103818386593344, 0.7097497443856369, 0.9980855780423019, 0.709576465639449, 0.510008084678354, 0.7411054980482331, 0.5442493501291712, 0.8078701290979885, 0.6059025968234913, 0.9183211233106041, 0.7030896100346813, 0.5437958702611988, 0.8496810472831231, 0.6704514513718394, 0.5342660003119345, 0.8598343442520195, 0.6986154047047659, 0.5730829491718783, 0.9491686345659234, 0.7934456554574516, 0.6694697717922248, 0.5700953525418164, 0.979851387181247, 0.8497148748212375, 0.7435005154685829, 0.6563715488121084, 0.584580910660784, 0.5252094119217982, 0.951942059108259, 0.8701345384036431, 0.8021552775908585, 0.7457537346352512, 0.699144126220548, 0.6609096818178618, 0.6299295404826495, 0.605322917807546, 0.5864065766260602, 0.5726626724863869, 0.5637148182287871, 0.5593107962113747, 0.5593107962113747, 0.5636804118067761, 0.572487918241257, 0.5859056038250364, 0.6042151539445688, 0.6278173083955285, 0.6572462447265689, 0.6931893987350531, 0.736513736155994, 0.7882998582294624, 0.8498857846536391, 0.9229228442723112, 0.5047234304614202, 0.5559844038676581, 0.6167951980406833, 0.6890758853110759, 0.7752103709749603, 0.8781679983700722, 0.5008301865704318, 0.5751721673894803, 0.6650428185440865, 0.7741514059614758, 0.9072086788611045, 0.5351113691719795, 0.6354447508917257, 0.7595550538002659, 0.9138396741034449, 0.5533013651798202, 0.6743360388129058, 0.8271152976064549, 0.5104852227414839, 0.634118362624187, 0.7926479532802337, 0.997002503735294, 0.6309156468949907, 0.8034316440928397, 0.5146983969969754, 0.6634784023789136, 0.8604485530851537, 0.5613082358016432, 0.7367170594896567, 0.9726967426074373, 0.6459314306377514, 0.862924020617621, 0.5797770763524641, 0.7836049547576273, 0.5326064926868248, 0.7281729392202683, 0.5006188957139344, 0.6922620667294249, 0.9626769365456066, 0.6731217642252484, 0.9465774809417554, 0.6692598595721005, 0.9516038628290805, 0.6802480738192255, 0.9778566061151366, 0.7066541880128917, 0.5134284334781166, 0.750086852034436, 0.550845031962789, 0.8133571175075556, 0.6036634856501389, 0.9007791074935666, 0.675584330620175, 0.5093272492566163, 0.7719491121545591, 0.5880081127739806, 0.9003874226851577, 0.6928762588631877, 0.5358964814644968, 0.8331515610268349, 0.6508996570522148, 0.511057933857403, 0.8065133018687141, 0.6395398448412069, 0.5096333138578367, 0.8162096042254416, 0.6567936659001601, 0.5310792532864576, 0.8630037865904935, 0.704561685146145, 0.5779607573464471, 0.9527321859382839, 0.7889813414801414, 0.6564571317783989, 0.5487571335960053, 0.9217404978370402, 0.7777185450500027, 0.6592379854525413, 0.5613823469869297, 0.9604901092979501, 0.8254211876779258, 0.7125706346750844, 0.6179323472572997, 0.5382770056186634, 0.9419847598326611, 0.8279162928216748, 0.7308948522566348, 0.6480981697744378, 0.5772124324553587, 0.5163345587198326, 0.9277886601996992, 0.8371842988520724, 0.7586982708346905, 0.6905339730643864, 0.6311912097541656, 0.5794138058290192, 0.534147102248627, 0.9890067440072235, 0.9194672073192157, 0.858408838083174, 0.8047582857029756, 0.7576044799000669, 0.716172984905532, 0.6798048255157979, 0.6479389743197449, 0.6200978465169433, 0.5958752743873753, 0.5749265342721941, 0.556960080076188, 0.5417307028866047, 0.5290338895377, 0.5187011963826668, 0.5105964901891876, 0.5046129375697831, 0.5006706489950191, 0.9974298085447647, 0.9974298085447647, 0.5006630093671963, 0.5045744391278776, 0.5104874208364074, 0.5184637867869762, 0.5285900326226594, 0.5409788615122529, 0.5557712522567286, 0.5731391038897514, 0.5932885255108754, 0.616463858538644, 0.6429525399602264, 0.673090940270862, 0.7072713395814917, 0.7459502409648545, 0.789658262896389, 0.8390119043274133, 0.8947275385991555, 0.9576380686569087, 0.5143563845325193, 0.5545404770741224, 0.6000301255841091, 0.6515952145014934, 0.7101369720543619, 0.7767123131844583, 0.8525631250188781, 0.939151567403608, 0.5191013546391036, 0.5758780653027555, 0.6411142523878334, 0.7162448288395326, 0.8029776010818197, 0.9033498012170471, 0.5098986182650911, 0.5776195285034235, 0.6565909484160009, 0.7489240505370011, 0.857166979716177, 0.984402703267797, 0.5671851512968752, 0.6558078311870119, 0.7608395541505568, 0.8856647935033826, 0.517214400893577, 0.6061106260471605]
fact_exp = [1, 1, 2, 3, 5, 7, 10, 13, 16, 19, 22, 26, 29, 33, 37, 41, 45, 49, 53, 57, 62, 66, 70, 75, 80, 84, 89, 94, 98, 103, 108, 113, 118, 123, 128, 133, 139, 144, 149, 154, 160, 165, 170, 176, 181, 187, 192, 198, 203, 209, 215, 220, 226, 232, 238, 243, 249, 255, 261, 267, 273, 279, 285, 290, 296, 303, 309, 315, 321, 327, 333, 339, 345, 351, 358, 364, 370, 376, 383, 389, 395, 402, 408, 414, 421, 427, 434, 440, 447, 453, 459, 466, 473, 479, 486, 492, 499, 505, 512, 519, 525, 532, 539, 545, 552, 559, 565, 572, 579, 586, 592, 599, 606, 613, 620, 627, 633, 640, 647, 654, 661, 668, 675, 682, 689, 696, 703, 710, 717, 724, 731, 738, 745, 752, 759, 766, 773, 780, 787, 794, 802, 809, 816, 823, 830, 837, 845, 852, 859, 866, 873, 881, 888, 895, 902, 910, 917, 924, 932, 939, 946, 953, 961, 968, 976, 983, 990, 998, 1005, 1012, 1020, 1027, 1035, 1042, 1050, 1057, 1065, 1072, 1079, 1087, 1094, 1102, 1109, 1117, 1124, 1132, 1140, 1147, 1155, 1162, 1170, 1177, 1185, 1193, 1200, 1208, 1215, 1223, 1231, 1238, 1246, 1254, 1261, 1269, 1277, 1284, 1292, 1300, 1307, 1315, 1323, 1330, 1338, 1346, 1354, 1361, 1369, 1377, 1385, 1392, 1400, 1408, 1416, 1424, 1431, 1439, 1447, 1455, 1463, 1471, 1478, 1486, 1494, 1502, 1510, 1518, 1526, 1533, 1541, 1549, 1557, 1565, 1573, 1581, 1589, 1597, 1605, 1613, 1621, 1629, 1637, 1645, 1653, 1661, 1669, 1676, 1684, 1693, 1701, 1709, 1717, 1725, 1733, 1741, 1749, 1757, 1765, 1773, 1781, 1789, 1797, 1805, 1813, 1821, 1829, 1838, 1846, 1854, 1862, 1870, 1878, 1886, 1894, 1903, 1911, 1919, 1927, 1935, 1943, 1952, 1960, 1968, 1976, 1984, 1992, 2001, 2009, 2017, 2025, 2034, 2042]
doublefact_odd = [1.0, 3.0, 15.0, 105.0, 945.0, 10395.0, 135135.0, 2027025.0, 34459425.0, 654729075.0, 13749310575.0, 316234143225.0, 7905853580625.0, 213458046676875.0, 6190283353629375.0, 1.9189878396251062e+17, 6.33265987076285e+18, 2.2164309547669976e+20, 8.200794532637892e+21, 3.1983098677287775e+23, 1.3113070457687988e+25, 5.638620296805835e+26, 2.5373791335626256e+28, 1.1925681927744342e+30, 5.843584144594727e+31, 2.980227913743311e+33, 1.5795207942839547e+35, 8.687364368561751e+36, 4.951797690080198e+38, 2.921560637147317e+40, 1.7821519886598634e+42, 1.1227557528557138e+44, 7.29791239356214e+45, 4.889601303686634e+47, 3.3738248995437775e+49, 2.395415678676082e+51, 1.7486534454335398e+53, 1.3114900840751548e+55, 1.0098473647378693e+57, 7.977794181429167e+58, 6.462013286957625e+60, 5.363471028174829e+62, 4.558950373948605e+64, 3.9662868253352865e+66, 3.529995274548405e+68, 3.212295699839048e+70, 2.987435000850315e+72, 2.838063250807799e+74, 2.7529213532835652e+76, 2.7253921397507295e+78, 2.7526460611482366e+80, 2.835225442982684e+82, 2.976986715131818e+84, 3.185375785191045e+86, 3.4720596058582394e+88, 3.8539861625026457e+90, 4.3550043636279895e+92, 5.008255018172188e+94, 5.85965837126146e+96, 6.972993461801137e+98, 8.437322088779376e+100, 1.0377906169198634e+103, 1.297238271149829e+105, 1.647492604360283e+107, 2.1252654596247653e+109, 2.784097752108442e+111, 3.7028500103042284e+113, 4.998847513910708e+115, 6.84842109405767e+117, 9.519305320740162e+119, 1.3422220502243628e+122, 1.9193775318208388e+124, 2.783097421140216e+126, 4.091153209076118e+128, 6.095818281523415e+130, 9.204685605100357e+132, 1.4083168975803547e+135, 2.1828911912495497e+137, 3.4271391702617933e+139, 5.4491512807162513e+141, 8.773133561953163e+143, 1.4300207705983658e+146, 2.3595342714873035e+148, 3.940422233383797e+150, 6.659313574418617e+152, 1.1387426212255834e+155, 1.9700247347202593e+157, 3.4475432857604537e+159, 6.102151615796004e+161, 1.0922851392274846e+164, 1.9770361020017472e+166, 3.617976066663197e+168, 6.693255723326915e+170, 1.2516388202621332e+173, 2.3655973702954314e+175, 4.518290977264274e+177, 8.72030158612005e+179, 1.7004588092934096e+182, 3.349903854308017e+184, 6.666308670072953e+186, 1.3399280426846636e+189, 2.7200539266498673e+191, 5.576110549632228e+193, 1.1542548837738713e+196, 2.412392707087391e+198, 5.090148611954395e+200, 1.0842016543462861e+203, 2.331033556844515e+205, 5.0583428183525975e+207, 1.107777077219219e+210, 2.448187340654474e+212, 5.459457769659476e+214, 1.228377998173382e+217, 2.7884180558535774e+219, 6.3854773479046924e+221, 1.475045267365984e+224, 3.436855472962743e+226, 8.076610361462445e+228, 1.9141566556665996e+231, 4.574834407043173e+233, 1.1025350920974046e+236, 2.6791602737966934e+238, 6.563942670801899e+240, 1.6212938396880689e+243, 4.037021660823292e+245, 1.0132924368666462e+248, 2.563629865272615e+250, 6.5372561564451684e+252, 1.6800748322064082e+255, 4.3513938154145973e+257, 1.1357137858232099e+260, 2.986927256715042e+262, 7.9153572302948615e+264, 2.113400380488728e+267, 5.685047023514678e+269, 1.5406477433724777e+272, 4.205968339406864e+274, 1.1566412933368878e+277, 3.203896382543179e+279, 8.938870907295469e+281, 2.5118227249500268e+284, 7.108458311608576e+286, 2.025910618808444e+289, 5.814363475980234e+291, 1.6803510445582878e+294, 4.889821539664618e+296, 1.432717711121733e+299, 4.226517247809112e+301, 1.2552756225993064e+304, 3.753274111571926e+306]

def gamma_stirling_delta(x):
    z = _fdiv(1.0, x * x)
    p = _gamma_stirling_delta_c[10]
    for k in range(9, 0 - 1, -1):
        p = p * z + _gamma_stirling_delta_c[k]
    return p / x if x else _fdiv(p, x)

def gamma_div_rem(x, a, q):
    p = gsl_dd_two_prod(q, a)
    return x - p.hi - p.lo

def gamma_pow_exp_scaled(a, x, d, s, m_out, dm_out, k_out):
    q = x / a if a else _fdiv(x, a)
    base = q
    dm = 0.0
    eb = 0
    e = [0]
    p = gsl_dd()
    m_out[0][m_out[1]] = 0.0
    dm_out[0][dm_out[1]] = 0.0
    k_out[0][k_out[1]] = 0
    if not a < 1e+20 or not abs(d) <= 1000000.0:
        return 1 if (d < -1000000.0 and a < 1e+20) and a * _log(q) + d < -794.4400719213812 else 0
    m = _pow(base, a)
    if (not (m > 1e-300 and m < 1e+280) and a == _floor(a)) and a <= 1000000.0:
        base = gsl_frexp(q, (e, 0))
        if base < 0.7071067811865476:
            base *= 2.0
            e[0] -= 1
        eb = e[0] * _int(a)
        m = _pow(base, a)
    if not (m > 1e-300 and m < 1e+280):
        h = _pow(base, 0.5 * a)
        if h > 1e-280 and h < 1e+280:
            f = gsl_frexp(h, (e, 0))
            f2 = gsl_dd_two_prod(f, f)
            m = f2.hi
            dm = f2.lo / m if m else _fdiv(f2.lo, m)
            eb += 2 * e[0]
        else:
            return a * _log(q) + d + s < -794.4400719213812
    k = _floor(d / 0.6931471805599453 + 0.5)
    t = d - k * 0.6931471803691238 - k * 1.9082149292705877e-10 + ((gamma_div_rem(x, a, q) / q if q else _fdiv(gamma_div_rem(x, a, q), q)) + s)
    p = gsl_dd_two_prod(m, _exp(t))
    m_out[0][m_out[1]] = p.hi
    dm_out[0][dm_out[1]] = dm + (p.lo / p.hi if p.hi else _fdiv(p.lo, p.hi))
    k_out[0][k_out[1]] = _int(k + float(eb))
    return 1

def cheb_eval_e(cs, x, result):
    d = 0.0
    dd = 0.0
    y = _fdiv(2.0 * x - cs.a - cs.b, cs.b - cs.a)
    y2 = 2.0 * y
    e = 0.0
    for j in range(cs.order, 1 - 1, -1):
        temp = d
        d = y2 * d - dd + cs.c[0][cs.c[1] + j]
        e += abs(y2 * temp) + abs(dd) + abs(cs.c[0][cs.c[1] + j])
        dd = temp
    temp = d
    d = y * d - dd + 0.5 * cs.c[0][cs.c[1]]
    e += abs(y * temp) + abs(dd) + 0.5 * abs(cs.c[0][cs.c[1]])
    result.val = d
    result.err = 2.220446049250313e-16 * e + abs(cs.c[0][cs.c[1] + cs.order])
    return 0

def gamma1p_H(x, result):
    num_cs = cheb_series_struct((_gamma1p_H_num, 0), 10, -1.0, 1.0, 10)
    den_cs = cheb_series_struct((_gamma1p_H_den, 0), 10, -1.0, 1.0, 10)
    p = gsl_sf_result_struct()
    q = gsl_sf_result_struct()
    if x == 0.0:
        result.val = 0.5772156649015329
        result.err = 0.0
        return 0
    if x == 1.0:
        result.val = 0.42278433509846713
        result.err = 0.0
        return 0
    t = (4.0 * x - 1.0) / 3.0
    status = cheb_eval_e(num_cs, t, p)
    if status:
        return status
    status = cheb_eval_e(den_cs, t, q)
    if status:
        return status
    result.val = _fdiv(0.5, 1.0 + x) + (p.val / q.val if q.val else _fdiv(p.val, q.val))
    result.err = _fdiv(p.err, abs(q.val)) + _fdiv(abs(p.val) * q.err, q.val * q.val) + 2.220446049250313e-16 * abs(_fdiv(0.5, 1.0 + x))
    return 0

def gamma1p_central(x, result):
    r = gsl_sf_result_struct()
    status = gamma1p_H(x, r)
    if status:
        return status
    result.val = 1.0 + x * (x - 1.0) * r.val
    result.err = abs(x * (x - 1.0)) * r.err + 4.440892098500626e-16 * abs(x * (x - 1.0) * r.val) + 2.220446049250313e-16 * abs(result.val)
    return 0

def gamma_low(x, result):
    tmp = gsl_sf_result_struct()
    n = _int(_floor(x))
    r = x - float(n)
    status = gamma1p_central(r, tmp)
    if status:
        return status
    prod = 1.0
    for k in range(n - 1):
        prod *= r + float(k + 1)
    result.val = tmp.val * prod
    result.err = abs(prod) * tmp.err + abs(tmp.val) * (2.0 * float(n - 1) * 2.220446049250313e-16 * abs(prod)) + 2.220446049250313e-16 * abs(result.val)
    return 0

def gamma_product(x, x_eps, n, prod, eps):
    p = gsl_dd(1.0, 0.0)
    rel = 0.0
    for i in range(n):
        f = x + float(i)
        p = gsl_dd_mul_d(p, f)
        rel += 1.0 / f if f else _fdiv(1.0, f)
    prod[0][prod[1]] = p.hi
    eps[0][eps[1]] = (p.lo / p.hi if p.hi else _fdiv(p.lo, p.hi)) + x_eps * rel

def gamma_stirling_exp_adj(x_adj, x_eps):
    return x_eps * _log(x_adj) + gamma_stirling_delta(x_adj)

def gamma_high_scaled(x, mant, exp2):
    return gamma_high_scaled_eps(x, 0.0, mant, exp2)

def gamma_high_scaled_eps(x, x_eps_in, mant, exp2):
    x_adj = x
    prod = [1.0]
    eps = [0.0]
    rexp2 = gsl_sf_result_struct()
    rexpm1 = gsl_sf_result_struct()
    a = gsl_dd()
    b = gsl_dd()
    c = gsl_dd()
    d = gsl_dd()
    n = 0
    e2 = [0]
    if x < 12.0:
        n = _int(_ceil(12.0 - x))
        x_adj = x + float(n)
        x_eps = x - (x_adj - float(n)) + x_eps_in
        gamma_product(x_adj - float(n), x_eps, n, (prod, 0), (eps, 0))
    else:
        x_eps = x_eps_in
    xi = _floor(x_adj + 0.5)
    xf = x_adj - xi
    mant0 = gsl_frexp(x_adj, (e2, 0))
    if mant0 < 0.7071067811865476:
        e2[0] -= 1
        mant0 *= 2.0
    a.hi = _pow(mant0, x_adj)
    a.lo = 0.0
    status = gsl_sf_exp2_e(float(e2[0]) * xf, rexp2)
    if status:
        return status
    a = gsl_dd_mul_d(a, rexp2.val)
    b.hi = _exp(-x_adj)
    b.lo = 0.0
    b = gsl_dd_mul_d(b, _sqrt(6.283185307179586 / x_adj if x_adj else _fdiv(6.283185307179586, x_adj)))
    c = gsl_dd_mul(a, b)
    d.hi = prod[0]
    d.lo = prod[0] * eps[0]
    c = gsl_dd_div(c, d)
    ea = gamma_stirling_exp_adj(x_adj, x_eps)
    status = gsl_sf_expm1_e(ea, rexpm1)
    if status:
        return status
    c.lo += c.hi * rexpm1.val
    mant.val = gsl_frexp(c.hi + c.lo, exp2)
    relerr = 6.661338147750939e-16 + _fdiv(rexp2.err, abs(rexp2.val)) + _fdiv(rexpm1.err, abs(1.0 + rexpm1.val))
    if n > 0:
        relerr += abs(eps[0])
    mant.err = abs(mant.val) * relerr
    exp2[0][exp2[1]] += e2[0] * _int(xi)
    return 0

def gamma_2_inf_scaled(x, mant, exp2):
    r = gsl_sf_result_struct()
    if x <= 10.0:
        status = gamma_low(x, r)
        if status:
            return status
        mant.val = gsl_frexp(r.val, exp2)
        mant.err = gsl_ldexp(r.err, -exp2[0][exp2[1]])
        return 0
    if x > 200.0:
        mant.val = _inf
        mant.err = _inf
        exp2[0][exp2[1]] = 0
        gsl_error('overflow', 16)
        return 16
    return gamma_high_scaled(x, mant, exp2)

def gamma_neg_small(x, result):
    r = x + 1.0
    p = x * r
    h = gsl_sf_result_struct()
    status = gamma1p_H(r, h)
    if status:
        return status
    a = 1.0 / p if p else _fdiv(1.0, p)
    ea = 6.661338147750939e-16 * abs(a)
    b = h.val
    eb = h.err
    result.val = a + b
    result.err = ea + eb + 2.220446049250313e-16 * abs(result.val)
    if gsl_isinf(result.val):
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    return 0

def gamma_neg_recurrence(x, result):
    n = _int(_ceil(-x))
    r = x + float(n)
    one_over_r = 1.0 / r if r else _fdiv(1.0, r)
    h = gsl_sf_result_struct()
    p = gsl_dd(1.0, 0.0)
    a = gsl_dd()
    q = gsl_dd()
    status = gamma1p_H(r, h)
    if status:
        return status
    term = (r - 1.0) * h.val
    a.hi = one_over_r + term
    a.lo = 0.0
    for k in range(n):
        p = gsl_dd_mul_d(p, x + float(k))
    q = gsl_dd_div(a, p)
    result.val = q.hi + q.lo
    result.err = 4.0 * float(n) * 2.220446049250313e-16 * abs(result.val)
    if gsl_isinf(result.val):
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    return 0

def gamma_neg_reflection(x, result):
    y = 1.0 - x
    y_eps = -x + (1.0 - y)
    s = gsl_sf_result_struct()
    gm = gsl_sf_result_struct()
    ge = [0]
    status = gsl_sf_sin_pi_e(x, s)
    if status:
        return status
    if s.val == 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if y > 200.0:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    status = gamma_high_scaled_eps(y, y_eps, gm, (ge, 0))
    if status:
        return status
    num = 3.141592653589793 / s.val if s.val else _fdiv(3.141592653589793, s.val)
    epsnum = _fdiv(3.141592653589793 * s.err, s.val * s.val) + 2.220446049250313e-16 * abs(num)
    qmant = num / gm.val if gm.val else _fdiv(num, gm.val)
    eqmant = _fdiv(epsnum, abs(gm.val)) + _fdiv(abs(num) * gm.err, gm.val * gm.val) + 4.440892098500626e-16 * abs(qmant)
    result.val = gsl_ldexp(qmant, -ge[0])
    if gsl_isinf(result.val):
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    elif result.val == 0.0:
        result.val = 0.0
        result.err = 2.2250738585072014e-308
        gsl_error('underflow', 15)
        return 15
    elif abs(result.val) < 2.2250738585072014e-308:
        result.err = 1e-323
        return 0
    else:
        result.err = gsl_ldexp(eqmant, -ge[0])
        return 0

def gamma_fallback_e(x, result):
    h = gsl_sf_result_struct()
    g = gsl_sf_result_struct()
    if x == 0.0 or (x < 0.0 and x == _floor(x)):
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif x < -10.0:
        return gamma_neg_reflection(x, result)
    elif x < -1.0:
        return gamma_neg_recurrence(x, result)
    elif x < 0.0:
        return gamma_neg_small(x, result)
    elif x < 1.0:
        one_over_x = 1.0 / x if x else _fdiv(1.0, x)
        eone_over_x = 2.220446049250313e-16 * abs(one_over_x)
        status = gamma1p_H(x, h)
        if status:
            return status
        term = (x - 1.0) * h.val
        eterm = abs(x - 1.0) * h.err + 4.440892098500626e-16 * abs(term) + 2.220446049250313e-16 * abs(x - 1.0) * abs(h.val)
        result.val = one_over_x + term
        result.err = eone_over_x + eterm + 2.220446049250313e-16 * abs(result.val)
        if gsl_isinf(result.val):
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        return 0
    elif x <= 2.0:
        return gamma1p_central(x - 1.0, result)
    elif x <= 10.0:
        return gamma_low(x, result)
    elif x <= 200.0:
        ge = [0]
        status = gamma_2_inf_scaled(x, g, (ge, 0))
        if status:
            return status
        result.val = gsl_ldexp(g.val, ge[0])
        result.err = gsl_ldexp(g.err, ge[0])
        if gsl_isinf(result.val):
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        return 0
    else:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16

def lngamma1p_near0(x, result):
    p = _lngamma1p_near0_P[0] + x * (_lngamma1p_near0_P[1] + x * (_lngamma1p_near0_P[2] + x * (_lngamma1p_near0_P[3] + x * (_lngamma1p_near0_P[4] + x * (_lngamma1p_near0_P[5] + x * (_lngamma1p_near0_P[6] + x * _lngamma1p_near0_P[7]))))))
    q = _lngamma1p_near0_Q[0] + x * (_lngamma1p_near0_Q[1] + x * (_lngamma1p_near0_Q[2] + x * (_lngamma1p_near0_Q[3] + x * (_lngamma1p_near0_Q[4] + x * (_lngamma1p_near0_Q[5] + x * (_lngamma1p_near0_Q[6] + x * _lngamma1p_near0_Q[7]))))))
    result.val = x * (-0.5772156649015329 + x * (0.8224670334241132 + x * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma1p_near1_y(y, result):
    p = _lngamma1p_near1_y_P[0] + y * (_lngamma1p_near1_y_P[1] + y * (_lngamma1p_near1_y_P[2] + y * (_lngamma1p_near1_y_P[3] + y * (_lngamma1p_near1_y_P[4] + y * (_lngamma1p_near1_y_P[5] + y * _lngamma1p_near1_y_P[6])))))
    q = _lngamma1p_near1_y_Q[0] + y * (_lngamma1p_near1_y_Q[1] + y * (_lngamma1p_near1_y_Q[2] + y * (_lngamma1p_near1_y_Q[3] + y * (_lngamma1p_near1_y_Q[4] + y * (_lngamma1p_near1_y_Q[5] + y * _lngamma1p_near1_y_Q[6])))))
    result.val = y * (0.42278433509846713 + y * (0.3224670334241132 + y * (p / q if q else _fdiv(p, q))))
    result.err = 3.552713678800501e-15 * abs(result.val)
    return 0

def lngamma1p_near1(x, result):
    return lngamma1p_near1_y(x - 1.0, result)

def lngamma1p_recurrence(x, result):
    r = gsl_sf_result_struct()
    l1px = gsl_sf_log1p(x)
    if x < -0.6:
        t = 1.0 + x
        status = lngamma1p_near0(t, r)
    else:
        status = lngamma1p_near1_y(x, r)
    if status:
        result.val = _nan
        result.err = _nan
        return status
    result.val = r.val - l1px
    result.err = r.err + 2.220446049250313e-16 * (abs(r.val) + 2.0 * (abs(l1px) + abs(result.val)))
    return 0

def gammastar_small_e(x, result):
    lg = gsl_sf_result_struct()
    lx = gsl_sf_result_struct()
    ex = gsl_sf_result_struct()
    status = lngamma1p_near0(x, lg)
    if status:
        return status
    status = gsl_sf_log_e(x, lx)
    if status:
        return status
    u = x * (1.0 - lx.val)
    eu = x * lx.err + 6.661338147750939e-16 * abs(u)
    l = lg.val + u
    el = lg.err + eu + 4.440892098500626e-16 * abs(l)
    status = gsl_sf_expm1_e(l, ex)
    if status:
        return status
    f = 1.0 + ex.val
    ef = ex.err + 2.220446049250313e-16 * abs(f)
    root = 2.5066282746310007 * _sqrt(x)
    eroot = 6.661338147750939e-16 * abs(root)
    result.val = f / root if root else _fdiv(f, root)
    result.err = abs(result.val) * (el + _fdiv(ef, abs(f)) + _fdiv(eroot, abs(root)) + 4.440892098500626e-16)
    if result.err < 2.6645352591003757e-15 * abs(result.val):
        result.err = 2.6645352591003757e-15 * abs(result.val)
    return 0

def gammastar_mid1_e(x, result):
    return cheb_eval_e(_gammastar_mid1_e_coef_cs, x, result)

def gammastar_mid2_e(x, result):
    return cheb_eval_e(_gammastar_mid2_e_coef_cs, x, result)

def gammastar_asym_e(x, result):
    result.val = _exp(gamma_stirling_delta(x))
    result.err = 4.440892098500626e-16 * abs(result.val)
    return 0

def gsl_sf_gamma_e(x, result):
    return gamma_fallback_e(x, result)

def gsl_sf_gammainv_e(x, result):
    tmp = gsl_sf_result_struct()
    gm = gsl_sf_result_struct()
    ge = [0]
    qexp = [0]
    if x < -10.0:
        status = gsl_sf_sin_pi_e(x, tmp)
        if status:
            return status
        if tmp.val == 0.0:
            result.val = 0.0
            result.err = 0.0
            return 0
        if -x > 200.0:
            result.val = -_inf if tmp.val < 0.0 else _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        status = gamma_2_inf_scaled(-x, gm, (ge, 0))
        if status:
            return status
        qmant = -x * tmp.val / 3.141592653589793 * gm.val
        qmant = gsl_frexp(qmant, (qexp, 0))
        qexp[0] += ge[0]
        result.val = gsl_ldexp(qmant, qexp[0])
        if gsl_isinf(result.val):
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        eqmant = abs(-x / 3.141592653589793) * tmp.err * abs(gm.val) + abs(-x * tmp.val / 3.141592653589793) * gm.err + 6.661338147750939e-16 * abs(qmant)
        result.err = gsl_ldexp(eqmant, qexp[0])
        return 0
    elif x < -0.5:
        n = _int(_ceil(-x - 0.5))
        if n < 1:
            n = 1
        r = x + float(n)
        status = gamma1p_H(r, tmp)
        if status:
            return status
        d = 1.0 + r * (r - 1.0) * tmp.val
        ed = abs(r * (r - 1.0)) * tmp.err + 4.440892098500626e-16 * abs(r * (r - 1.0) * tmp.val) + 2.220446049250313e-16 * abs(d)
        base = r / d if d else _fdiv(r, d)
        ebase = abs(base) * (2.220446049250313e-16 + _fdiv(ed, abs(d)))
        p = 1.0
        for k in range(n):
            p *= x + float(k)
        eprod = float(n) * 2.220446049250313e-16 * abs(p)
        result.val = p * base
        result.err = abs(base) * eprod + abs(p) * ebase + 2.220446049250313e-16 * abs(result.val)
        return 0
    elif x <= 1.0:
        status = gamma1p_H(x, tmp)
        if status:
            return status
        d = 1.0 + x * (x - 1.0) * tmp.val
        ed = abs(x * (x - 1.0)) * tmp.err + 4.440892098500626e-16 * abs(x * (x - 1.0) * tmp.val) + 2.220446049250313e-16 * abs(d)
        result.val = x / d if d else _fdiv(x, d)
        result.err = abs(result.val) * (2.220446049250313e-16 + _fdiv(ed, abs(d)))
        return 0
    elif x <= 2.0:
        r = x - 1.0
        status = gamma1p_H(r, tmp)
        if status:
            return status
        term = r * (r - 1.0) * tmp.val
        d = 1.0 + term
        ed = abs(r * (r - 1.0)) * tmp.err + 4.440892098500626e-16 * abs(term) + 2.220446049250313e-16 * abs(d)
        result.val = 1.0 / d if d else _fdiv(1.0, d)
        result.err = abs(result.val) * (2.220446049250313e-16 + _fdiv(ed, abs(d)))
        return 0
    elif x <= 200.0:
        status = gamma_2_inf_scaled(x, gm, (ge, 0))
        if status:
            return status
        result.val = gsl_ldexp(1.0 / gm.val if gm.val else _fdiv(1.0, gm.val), -ge[0])
        if abs(result.val) < 2.2250738585072014e-308:
            result.err = 5e-324
        else:
            result.err = abs(result.val) * (2.220446049250313e-16 + _fdiv(gm.err, abs(gm.val)))
        return 0
    else:
        result.val = 0.0
        result.err = 5e-324
        return 0

def gsl_sf_gammastar_e(x, result):
    if x <= 0.0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    if x < 0.4:
        return gammastar_small_e(x, result)
    elif x < 2.0:
        return gammastar_mid1_e(x, result)
    elif x < 16.0:
        return gammastar_mid2_e(x, result)
    else:
        return gammastar_asym_e(x, result)

def gsl_sf_taylorcoeff_e(n, x, result):
    if x < 0.0 or n < 0:
        result.val = _nan
        result.err = _nan
        gsl_error('domain error', 1)
        return 1
    elif n == 0:
        result.val = 1.0
        result.err = 0.0
        return 0
    elif n == 1:
        result.val = x
        result.err = 0.0
        return 0
    elif x == 0.0:
        result.val = 0.0
        result.err = 0.0
        return 0
    elif n <= 300:
        e = [0]
        m = [0.0]
        m[0] = gsl_frexp(x, (e, 0))
        p = _pow(m[0], float(n))
        p = p / fact_mant[n] if fact_mant[n] else _fdiv(p, fact_mant[n])
        scale = n * e[0] - fact_exp[n]
        y = gsl_ldexp(p, scale)
        if gsl_isinf(y):
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        elif y == 0.0:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            gsl_error('underflow', 15)
            return 15
        else:
            result.val = y
            if abs(y) < 2.2250738585072014e-308:
                result.err = 1e-323
            else:
                result.err = 1.7763568394002505e-15 * abs(y)
            return 0
    else:
        nd = float(n)
        delta = gamma_stirling_delta(nd)
        m = [0.0]
        dm = [0.0]
        k = [0]
        if gamma_pow_exp_scaled(nd, x, nd, -delta, (m, 0), (dm, 0), (k, 0)):
            sq = _sqrt(nd)
            s = 0.3989422804014327 / sq if sq else _fdiv(0.3989422804014327, sq)
            p_1 = gsl_dd()
            w = gsl_dd()
            p_1 = gsl_dd_two_prod(sq, sq)
            ds = nd - p_1.hi - p_1.lo
            p_1 = gsl_dd_two_prod(s, sq)
            ds = (0.3989422804014327 - p_1.hi - p_1.lo + -2.49232720227773e-17) / 0.3989422804014327 - _fdiv(ds, 2.0 * nd)
            w = gsl_dd_two_prod(m[0], s)
            y = gsl_ldexp(w.hi + (w.lo + w.hi * (dm[0] + ds)), k[0])
            if gsl_isinf(y):
                result.val = _inf
                result.err = _inf
                gsl_error('overflow', 16)
                return 16
            elif y == 0.0:
                result.val = 0.0
                result.err = 2.2250738585072014e-308
                gsl_error('underflow', 15)
                return 15
            result.val = y
            if abs(y) < 2.2250738585072014e-308:
                result.err = 1e-323
            else:
                result.err = 8.881784197001252e-16 * abs(y)
            return 0
        log_sqrt_2pi = gsl_dd(0.9189385332046728, -3.8782941580672414e-17)
        xd = gsl_dd()
        L = gsl_dd()
        h = gsl_dd()
        y_1 = gsl_dd()
        xd.hi = x
        xd.lo = 0.0
        L = gsl_dd_mul_d(gsl_dd_add_d(gsl_dd_log(gsl_dd_div_d(xd, nd)), 1.0), nd)
        xd.hi = nd
        h = gsl_dd_add(gsl_dd_mul_d(gsl_dd_log(xd), 0.5), log_sqrt_2pi)
        L = gsl_dd_sub_d(gsl_dd_sub(L, h), delta)
        if L.hi > 709.782712893384:
            result.val = _inf
            result.err = _inf
            gsl_error('overflow', 16)
            return 16
        elif L.hi < -745.3964185322641:
            result.val = 0.0
            result.err = 2.2250738585072014e-308
            gsl_error('underflow', 15)
            return 15
        y_1 = gsl_dd_exp(L)
        result.val = y_1.hi + y_1.lo
        if abs(result.val) < 2.2250738585072014e-308:
            result.err = 1e-323
        else:
            result.err = 8.881784197001252e-16 * abs(result.val)
        return 0

def gsl_sf_fact_e(n, result):
    if n > 170:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    result.val = gsl_ldexp(fact_mant[n], fact_exp[n])
    if n <= 22:
        result.err = 0.0
    else:
        result.err = 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_doublefact_e(n, result):
    if n > 300:
        result.val = _inf
        result.err = _inf
        gsl_error('overflow', 16)
        return 16
    if n & 1:
        result.val = doublefact_odd[n // 2]
    else:
        k = n // 2
        result.val = gsl_ldexp(fact_mant[k], fact_exp[k] + _i32(k))
    result.err = 2.220446049250313e-16 * abs(result.val)
    return 0

def gsl_sf_lnfact_e(n, result):
    if n <= 300:
        e2 = float(fact_exp[n]) * 0.6931471805599453
        result.val = _log(fact_mant[n]) + e2
        result.err = 6.661338147750939e-16 * abs(result.val) + 4.440892098500626e-16 * abs(e2)
        return 0
    else:
        return gsl_sf_lngamma_e(n + 1.0, result)

def gsl_sf_lndoublefact_e(n, result):
    l2 = 0.6931471805599453
    if n <= 300:
        if n == 0 or n == 1:
            result.val = 0.0
            result.err = 0.0
            return 0
        elif n & 1 == 0:
            k = n // 2
            v = float(k) * l2 + _log(fact_mant[k]) + float(fact_exp[k]) * l2
        else:
            k = (n + 1 & 4294967295) // 2
            v = _log(fact_mant[2 * k]) - _log(fact_mant[k]) + float(fact_exp[2 * k] - fact_exp[k] - _i32(k)) * l2
        result.val = v
        result.err = 1.1102230246251565e-15 * abs(v) + 4.440892098500626e-16 * float(n) * l2
        return 0
    elif n & 1:
        lg = gsl_sf_result_struct()
        gsl_sf_lngamma_e(0.5 * (n + 2.0), lg)
        result.val = 0.5 * (n + 1.0) * l2 - 0.5723649429247001 + lg.val
        result.err = 4.440892098500626e-16 * abs(result.val) + lg.err
        return 0
    else:
        lg = gsl_sf_result_struct()
        gsl_sf_lngamma_e(0.5 * n + 1.0, lg)
        result.val = 0.5 * n * l2 + lg.val
        result.err = 4.440892098500626e-16 * abs(result.val) + lg.err
        return 0

def gsl_sf_gamma(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gamma_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_gamma_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gammainv(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gammainv_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_gammainv_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_gammastar(x):
    result = gsl_sf_result_struct()
    status = gsl_sf_gammastar_e(x, result)
    if status != 0:
        gsl_error('gsl_sf_gammastar_e(x, &result)', status)
        return result.val
    return result.val

def gsl_sf_taylorcoeff(n, x):
    result = gsl_sf_result_struct()
    status = gsl_sf_taylorcoeff_e(n, x, result)
    if status != 0:
        gsl_error('gsl_sf_taylorcoeff_e(n, x, &result)', status)
        return result.val
    return result.val

def gsl_sf_fact(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_fact_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_fact_e(n, &result)', status)
        return result.val
    return result.val

def gsl_sf_doublefact(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_doublefact_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_doublefact_e(n, &result)', status)
        return result.val
    return result.val

def gsl_sf_lnfact(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_lnfact_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_lnfact_e(n, &result)', status)
        return result.val
    return result.val

def gsl_sf_lndoublefact(n):
    result = gsl_sf_result_struct()
    status = gsl_sf_lndoublefact_e(n, result)
    if status != 0:
        gsl_error('gsl_sf_lndoublefact_e(n, &result)', status)
        return result.val
    return result.val
from ...dd.dd import gsl_dd_add, gsl_dd_add_d, gsl_dd_div, gsl_dd_div_d, gsl_dd_exp, gsl_dd_log, gsl_dd_mul, gsl_dd_mul_d, gsl_dd_sub, gsl_dd_sub_d, gsl_dd_two_prod
from ..._err import gsl_error
from ...sys.ldfrexp import gsl_frexp, gsl_ldexp
from ...sys.infnan import gsl_isinf
from ...specfunc.exp_.exp2 import gsl_sf_exp2_e
from ...specfunc.exp_.expm1 import gsl_sf_expm1_e
from ...specfunc.gamma_.lngamma import gsl_sf_lngamma_e
from ...specfunc.log_.log1p import gsl_sf_log1p
from ...specfunc.log import gsl_sf_log_e
from ...specfunc.sincos_pi import gsl_sf_sin_pi_e
