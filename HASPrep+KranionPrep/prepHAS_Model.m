function Modl = prepHAS_Model(Modl, ph, th, Foc_ijk, xtilt,pHAS)

% Rotate to account for x-tilt of transducer
if isfield(pHAS,'minbone')
    Modl = rotvolpivrecenter_interpbone(Modl, [Foc_ijk(1),Foc_ijk(2),Foc_ijk(3)],0,xtilt,pHAS);
else
    Modl = rotvolpivrecenterOrig(Modl, [Foc_ijk(1),Foc_ijk(2),Foc_ijk(3)],0,xtilt);
end


% Rotate to put plate in proper orientation
xCent = ceil(size(Modl,1)/2);
yCent = ceil(size(Modl,2)/2);
if isfield(pHAS,'minbone')
    Modl = rotvolpivrecenter_interpbone(Modl, [xCent,yCent,Foc_ijk(3)],ph, th,pHAS);
else
    Modl = rotvolpivrecenterOrig(Modl, [xCent,yCent,Foc_ijk(3)],ph, th);
end


% Reverse x and y axes to match Kranion coordinates
Modl = Modl(end:-1:1,end:-1:1,:);
