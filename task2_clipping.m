function [clipped,Rout] = task2_clipping(inputFile,aoi,outputFile,opts)
%TASK2_CLIPPING Crop to a polygon shapefile or [xmin xmax ymin ymax].
% Example: task2_clipping('image.tif','aoi.shp','clipped.tif')
% Cells are selected by center; geographic bounding boxes use lon/lat.
arguments
    inputFile (1,1) string
    aoi
    outputFile (1,1) string
    opts.NoData double = []
    opts.AllowMissingShapeCRS (1,1) logical = false
    opts.Visualize (1,1) logical = false
end
assert(inputFile~=outputFile,'rs:Output','Do not overwrite the input.');
[A,R,meta]=rs.readRaster(inputFile,opts.NoData);
if ischar(aoi)||isstring(aoi)
    [P,box]=rs.polygon(aoi,meta,opts.AllowMissingShapeCRS);
else
    validateattributes(aoi,{'numeric'},{'vector','numel',4,'finite','real'});
    box=double(aoi(:)'); P=[];
    assert(box(1)<box(2)&&box(3)<box(4),'rs:Bounds','Invalid AOI limits.');
end
[c,r]=rs.intrinsic(R,box(1:2),box(3:4));
cs=max(1,ceil(min(c)-1e-9)); ce=min(size(A,2),floor(max(c)+1e-9));
rs0=max(1,ceil(min(r)-1e-9)); re=min(size(A,1),floor(max(r)+1e-9));
assert(cs<=ce&&rs0<=re,'rs:NoOverlap','AOI contains no raster cell centers.');
clipped=A(rs0:re,cs:ce,:);
[x,y]=rs.xy(R,[cs-.5,ce+.5],[rs0-.5,re+.5]);
Rout=rs.reference(R,sort(x),sort(y),[size(clipped,1),size(clipped,2)]);
if ~isempty(P)
    [x,y]=rs.grid(Rout); keep=reshape(isinterior(P,x(:),y(:)),size(x));
    assert(any(keep(:)),'rs:NoOverlap','Polygon contains no raster cell centers.');
    for b=1:size(clipped,3)
        v=clipped(:,:,b); v(~keep)=NaN; clipped(:,:,b)=v;
    end
end
rs.writeRaster(outputFile,clipped,Rout,meta);
fprintf('Raster pixels: %d -> %d (%.1f%% reduction in grid size)\n',numel(A(:,:,1)),numel(clipped(:,:,1)),100*(1-numel(clipped(:,:,1))/numel(A(:,:,1))));
if opts.Visualize
    figure('Name','Clipping'); subplot(1,2,1); imagesc(A(:,:,1)); axis image; title('Original');
    subplot(1,2,2); imagesc(clipped(:,:,1)); axis image; title('Clipped');
end
end
