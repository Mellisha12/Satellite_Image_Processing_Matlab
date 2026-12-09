function [stack,Rout] = task3_layer_stacking(bandFiles,outputFile,opts)
%TASK3_LAYER_STACKING Align single-band GeoTIFFs to the first band's grid.
% Example: task3_layer_stacking(["B2.tif","B3.tif","B4.tif"],"stack.tif")
% Nearest is default to preserve DN values; linear is optional for continuous data.
arguments
    bandFiles (1,:) string
    outputFile (1,1) string
    opts.Method (1,1) string {mustBeMember(opts.Method,["nearest","linear"])} = "nearest"
    opts.NoData double = []
    opts.Visualize (1,1) logical = false
end
nb=numel(bandFiles);
assert(nb>=2,'rs:Inputs','Provide at least two single-band rasters.');
assert(~any(bandFiles==outputFile),'rs:Output','Do not overwrite an input.');
[a,Rout,meta]=rs.readRaster(bandFiles(1),opts.NoData);
assert(size(a,3)==1,'rs:Bands','Expected single-band raster.');
rs.checkGrid(Rout.RasterSize,nb);
stack=nan([Rout.RasterSize,nb]); stack(:,:,1)=a;
[x,y]=rs.grid(Rout);
[cc,rr]=meshgrid(1:size(stack,2),1:size(stack,1));
for b=2:nb
    [a,R,m]=rs.readRaster(bandFiles(b),opts.NoData);
    rs.checkCRS(meta,m);
    assert(size(a,3)==1,'rs:Bands','Expected single-band raster: %s',bandFiles(b));
    % Checking the whole intrinsic mapping also accounts for orientation.
    [c,r]=rs.intrinsic(R,x,y);
    if isequal(R.RasterSize,Rout.RasterSize)&&all(abs(c(:)-cc(:))<1e-8)&&all(abs(r(:)-rr(:))<1e-8)
        stack(:,:,b)=a;
    else
        stack(:,:,b)=rs.resample(a,R,x,y,opts.Method);
    end
    assert(any(isfinite(reshape(stack(:,:,b),[],1))),'rs:NoOverlap','Band %d has no valid pixels on reference grid.',b);
end
rs.writeRaster(outputFile,stack,Rout,meta);
if opts.Visualize && nb>=3
    figure('Name','Band composites'); subplot(1,2,1); image(rs.rgb(stack,[3 2 1])); axis image off; title('RGB (B,G,R order assumed)');
    if nb>=4, subplot(1,2,2); image(rs.rgb(stack,[4 3 2])); axis image off; title('NIR-R-G'); end
end
end
