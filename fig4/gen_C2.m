function [C2] = gen_C2(nPtsX,nPtsY,BC,polz)

assert(BC(1)==0);
assert(BC(2)==0);

switch polz
    case 'TM'
        nVals = (nPtsX-1)*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(nPtsY-1);
        xXvec = zeros(nVals,1);
        yXvec = zeros(nVals,1);
        mXvec = zeros(nVals,1);
        xYvec = zeros(nVals,1);
        yYvec = zeros(nVals,1);
        mYvec = zeros(nVals,1);

        iiX = 1;
        iiY = 1;

        for yy=1:nPtsY
            for xx=1:(nPtsX-1)
                idxCur = (nPtsX-1)*(yy-1) + xx;
                idxMirrorX = (nPtsX-1)*(yy-1) + ((nPtsX-1) - (xx-1));
                idxMirrorY = (nPtsX-1)*(nPtsY-1 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end
        for yy=1:(nPtsY-1)
            for xx=1:nPtsX
                idxCur = (nPtsX-1)*nPtsY + nPtsX*(yy-1) + xx;
                idxMirrorX = (nPtsX-1)*nPtsY + nPtsX*(yy-1) + (nPtsX - (xx-1));
                idxMirrorY = (nPtsX-1)*nPtsY + nPtsX*(nPtsY-2 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end
        for yy=1:(nPtsY-1)
            for xx=1:(nPtsX-1)
                idxCur = (nPtsX-1)*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(yy-1) + xx;
                idxMirrorX = (nPtsX-1)*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(yy-1) + (nPtsX-1 - (xx-1));
                idxMirrorY = (nPtsX-1)*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(nPtsY-2 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end

    case 'TE'
        nVals = nPtsX*nPtsY + (nPtsX-1)*nPtsY + nPtsX*(nPtsY-1);
        xXvec = zeros(nVals,1);
        yXvec = zeros(nVals,1);
        mXvec = zeros(nVals,1);
        xYvec = zeros(nVals,1);
        yYvec = zeros(nVals,1);
        mYvec = zeros(nVals,1);

        iiX = 1;
        iiY = 1;

        for yy=1:nPtsY
            for xx=1:nPtsX
                idxCur = nPtsX*(yy-1) + xx;
                idxMirrorX = nPtsX*(yy-1) + (nPtsX - (xx-1));
                idxMirrorY = nPtsX*(nPtsY-1 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end
        for yy=1:(nPtsY-1)
            for xx=1:nPtsX
                idxCur = nPtsX*nPtsY + nPtsX*(yy-1) + xx;
                idxMirrorX = nPtsX*nPtsY + nPtsX*(yy-1) + (nPtsX - (xx-1));
                idxMirrorY = nPtsX*nPtsY + nPtsX*(nPtsY-2 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end
        for yy=1:nPtsY
            for xx=1:(nPtsX-1)
                idxCur = nPtsX*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(yy-1) + xx;
                idxMirrorX = nPtsX*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(yy-1) + (nPtsX-1 - (xx-1));
                idxMirrorY = nPtsX*nPtsY + nPtsX*(nPtsY-1) + (nPtsX-1)*(nPtsY-1 - (yy-1)) + xx;

                xXvec(iiX) = idxMirrorX; yXvec(iiX) = idxCur; mXvec(iiX) = 1; iiX=iiX+1;
                xYvec(iiY) = idxMirrorY; yYvec(iiY) = idxCur; mYvec(iiY) = 1; iiY=iiY+1;
            end
        end
end

mirrorX = sparse(xXvec,yXvec,mXvec,nVals,nVals);
mirrorY = sparse(xYvec,yYvec,mYvec,nVals,nVals);

assert(isequal(mirrorX*mirrorX,speye(nVals,nVals)));
assert(isequal(mirrorY*mirrorY,speye(nVals,nVals)));
assert(isequal(mirrorX*mirrorY,mirrorY*mirrorX));

C2 = mirrorX*mirrorY;

end