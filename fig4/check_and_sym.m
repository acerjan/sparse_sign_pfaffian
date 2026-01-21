function [symX,symY,symEpsMu] = check_and_sym(XX,YY,epsMu,WW,C2,nPtsX,nPtsY,BC,polz)

% errorTol = 1e-7;
errorTol = 1e-9;
checkXX = C2*XX+XX*C2;
assert(sum(sum(abs(checkXX)))<errorTol);
checkYY = C2*YY+YY*C2;
assert(sum(sum(abs(checkYY)))<errorTol);

symX = (XX - C2*XX*C2)/2;
symY = (YY - C2*YY*C2)/2;
assert(issparse(symX));
assert(issparse(symY));

assert(isequal(C2*symX,-symX*C2));
assert(isequal(C2*symY,-symY*C2));

symEpsMu = (C2*epsMu*C2 + conj(epsMu))/2;

CHECK_INV_PLOTS=0;
if CHECK_INV_PLOTS
    switch polz
        case 'TM'
            f1Len = (nPtsX-1)*nPtsY;
            f2Len = nPtsX*(nPtsY-1);
            f3Len = (nPtsX-1)*(nPtsY-1);
        case 'TE'
            f1Len = nPtsX*nPtsY;
            f2Len = nPtsX*(nPtsY-1);
            f3Len = (nPtsX-1)*nPtsY;
    end
    XXm = C2*XX*C2;
    YYm = C2*YY*C2;
    figure(10);
    for ii=1:f1Len
        plot(XX(ii,ii),YY(ii,ii),'Marker','x','Color','r');
        hold on;
        plot(XXm(ii,ii),YYm(ii,ii),'Marker','o','Color','g');
    end
    for ii=(f1Len+1):(f1Len+f2Len)
        plot(XX(ii,ii),YY(ii,ii),'Marker','>','Color','r');
        plot(XXm(ii,ii),YYm(ii,ii),'Marker','<','Color','g');
    end
    for ii=(f1Len+f2Len+1):(f1Len+f2Len+f3Len)
        plot(XX(ii,ii),YY(ii,ii),'Marker','^','Color','r');
        plot(XXm(ii,ii),YYm(ii,ii),'Marker','+','Color','g');
    end
    figure(10); hold off;
    assert(false);
end

CHECK_EPS_AVE_PLOTS=0;
if CHECK_EPS_AVE_PLOTS
    switch polz
        case 'TM'
            epsMuSysTM = symEpsMu;
            epsZZ = diag(epsMuSysTM((nPtsX-1)*nPtsY+nPtsX*(nPtsY-1)+1:(nPtsX-1)*nPtsY+nPtsX*(nPtsY-1)+(nPtsX-1)*(nPtsY-1),(nPtsX-1)*nPtsY+nPtsX*(nPtsY-1)+1:(nPtsX-1)*nPtsY+nPtsX*(nPtsY-1)+(nPtsX-1)*(nPtsY-1)));
            epsZZ = reshape(epsZZ,nPtsX-1,nPtsY-1);
            figure(1);
            imagesc(epsZZ);
            axis equal;
        case 'TE'
            epsMuSysTE = symEpsMu;
            epsXX = diag(epsMuSysTE((nPtsX*nPtsY+1):(nPtsX*nPtsY+nPtsX*(nPtsY-1)),(nPtsX*nPtsY+1):(nPtsX*nPtsY+nPtsX*(nPtsY-1))));
            epsYY = diag(epsMuSysTE((nPtsX*nPtsY+nPtsX*(nPtsY-1)+1):end,(nPtsX*nPtsY+nPtsX*(nPtsY-1)+1):end));
            epsXX = reshape(epsXX,nPtsX,nPtsY-1);
            epsYY = reshape(epsYY,nPtsX-1,nPtsY);
            figure(1);
            imagesc(epsXX);
            axis equal;
            figure(2);
            imagesc(epsYY);
            axis equal;

            epsXY = epsMuSysTE((nPtsX*nPtsY+1):(nPtsX*nPtsY+nPtsX*(nPtsY-1)),(nPtsX*nPtsY+nPtsX*(nPtsY-1)+1):end);
            figure(3);
            imagesc(imag(epsXY));
    end

    assert(false);
end

checkEps = C2*symEpsMu*C2 - conj(symEpsMu);
assert(sum(sum(abs(checkEps)))<errorTol);

checkWW = C2*WW*C2 - conj(WW);
assert(sum(sum(abs(checkWW)))<errorTol);

%assert(isequal(mirrorY*symEpsMu,symEpsMu*mirrorY));

%checkEE = mirrorX*mirrorY*symEpsMu-symEpsMu*mirrorY*mirrorX;
%checkEE(abs(checkEE) < errorTol) = 0;
%assert(sum(sum(abs(checkEE)))==0);

%figure(1);
%imagesc(WW);
%figure(2);
%imagesc(mirrorX*mirrorY);
%figure(3);
%imagesc(WW - mirrorX*mirrorY*WW*mirrorY*mirrorX);

%assert(isequal(mirrorX*mirrorY*WW,WW*mirrorY*mirrorX));
end