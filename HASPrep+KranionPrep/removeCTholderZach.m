function maskModl = removeCTholderZach(Modl)

    BW = zeros(size(Modl));
    BW(Modl ~= 1) = 1;
    CC = bwconncomp(BW, 26);  % 26-connectivity for 3D (face, edge, and corner neighbors)
    [nx,ny,nz] = size(Modl);
    start_row = ceil(nx/2); 
    start_col = ceil(ny/2);
    start_page = ceil(nz/2);  
    start_idx = sub2ind(size(BW), start_row, start_col, start_page);
    connected_array = zeros(size(BW));
    for i = 1:CC.NumObjects
        if ismember(start_idx, CC.PixelIdxList{i})
            connected_array(CC.PixelIdxList{i}) = 1;
            break;
        end
    end
    Modl(connected_array == 0) = 1;
    maskModl = Modl;
end