function [LL] = get_L_skew(XX, YY, HH, C2, II, kappa, omegaLook, options)
% 
% kappa*LL_XY+LL_HH+omegaLook*LL_omega

arguments
    XX, YY, HH, C2, II, kappa, omegaLook, 
    options.todo = 0
end

W = (1/sqrt(2)) * ( C2 + 1j*II );

WXW = W*XX*W';
WYW = W*YY*W';
WHW = W*HH*W';

checkWX = WXW + conj(WXW); % WXW is purely imag
assert(sum(sum(abs(checkWX)))<1e-9);

checkWXt = WXW + transpose(WXW); % WXW is skew
assert(sum(sum(abs(checkWXt)))<1e-9);

checkWY = WYW + conj(WYW); % WYW is purely imag
assert(sum(sum(abs(checkWY)))<1e-9);

checkWYt = WYW + transpose(WYW); % WXW is skew
assert(sum(sum(abs(checkWYt)))<1e-9);

checkWH = WHW - conj(WHW); % WXW is purely real
assert(sum(sum(abs(checkWH)))<1e-9);

checkWHt = WHW - transpose(WHW); % WXW is symmetric
% check_hermitian_H = ishermitian(HH)
% check_hermitian_WHW = ishermitian(WHW)
% normest_antihermitian_WHW = normest(WHW-WHW')
assert(sum(sum(abs(WHW-WHW')))<1e-9);
assert(sum(sum(abs(checkWHt)))<1e-9);

LL = [                          kappa*(WYW - 0*II), kappa*(WXW - 0*II) - 1i*(WHW - omegaLook*II) ; ...
      kappa*(WXW - 0*II) + 1i*(WHW - omegaLook*II),                          -kappa*(WYW - 0*II)];

checkLL = LL + transpose(LL);
% check_issymmetricLL = issymmetric(LL, "skew")
% normest(LL-transpose(LL))/normest(LL+transpose(LL))
assert(sum(sum(abs(checkLL)))<1e-9);

end
