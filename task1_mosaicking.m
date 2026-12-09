function [mosaic,Rout] = task1_mosaicking(inputFiles,outputFile,opts)
%TASK1_MOSAICKING Same-CRS mosaicking with optional cutlines and balancing.
% Example: task1_mosaicking(["tile_1.tif","tile_2.tif"],'mosaic.tif')
% Balance is off by default: gain/offset changes scientific pixel values.
arguments
    inputFiles (1,:) string
    outputFile (1,1) string
    opts.Cutlines (1,:) string = strings(1,0)
    opts.FeatherWidth (1,1) double {mustBeFinite,mustBePositive} = 30
    opts.Balance (1,1) logical = false
    opts.MinOverlap (1,1) double {mustBeInteger,mustBeGreaterThanOrEqual(opts.MinOverlap,2)} = 50
    opts.NoData double = []
    opts.Method (1,1) string {mustBeMember(opts.Method,["linear","nearest"])} = "linear"
    opts.AllowMissingShapeCRS (1,1) logical = false
    opts.Visualize (1,1) logical = false
end
n=numel(inputFiles);
assert(n>=2,'rs:Inputs','Supply at least two tiles.');
assert(isempty(opts.Cutlines)||numel(opts.Cutlines)==n,'rs:Cutlines','Supply one cutline per tile (empty string to skip).');
assert(~any(inputFiles==outputFile),'rs:Output','Do not overwrite an input.');
% Read metadata and dimensions one tile at a time; avoid retaining all tiles.
xl=[inf,-inf]; yl=xl; dx=inf; dy=inf;
for i=1:n
    [a,R,m]=rs.readRaster(inputFiles(i),opts.NoData);
    if i==1, base=R; meta=m; nb=size(a,3); else
        rs.checkCRS(meta,m);
        assert(size(a,3)==nb,'rs:Bands','All tiles must have the same number/order of bands.');
    end
    [xx,yy,sx,sy]=rs.limits(R);
    xl=[min(xl(1),xx(1)),max(xl(2),xx(2))];
    yl=[min(yl(1),yy(1)),max(yl(2),yy(2))]; dx=min(dx,sx); dy=min(dy,sy);
    clear a
end
if isa(base,'map.rasterref.GeographicCellsReference')
    assert(diff(xl)<=180,'rs:Longitude','Large/antimeridian geographic mosaics are unsupported.');
end
% Anchor at west/north; ceil ensures complete coverage (roundoff tolerance).
nc=max(1,ceil(diff(xl)/dx-1e-9)); nr=max(1,ceil(diff(yl)/dy-1e-9));
rs.checkGrid([nr,nc],nb);
Rout=rs.reference(base,[xl(1),xl(1)+nc*dx],[yl(2)-nr*dy,yl(2)],[nr,nc],false);
[x,y]=rs.grid(Rout);
sums=zeros(nr,nc,nb); weights=zeros(nr,nc);
for i=1:n
    [a,R]=rs.readRaster(inputFiles(i),opts.NoData);
    tile=rs.resample(a,R,x,y,opts.Method); clear a
    valid=all(isfinite(tile),3);
    if ~isempty(opts.Cutlines)&&strlength(opts.Cutlines(i))>0
        P=rs.polygon(opts.Cutlines(i),meta,opts.AllowMissingShapeCRS);
        valid=valid & reshape(isinterior(P,x(:),y(:)),size(x));
    end
    overlap=valid & weights>0;
    if opts.Balance && i>1
        if nnz(overlap)>=opts.MinOverlap
            for b=1:nb
                s=sums(:,:,b); v=tile(:,:,b);
                ref=s(overlap)./weights(overlap); cur=v(overlap);
                if std(cur)>eps && std(ref)>eps
                    gain=std(ref)/std(cur); offset=mean(ref)-gain*mean(cur);
                    v(valid)=gain*v(valid)+offset; tile(:,:,b)=v;
                else
                    warning('rs:ConstantOverlap','Skipping balance for tile %d band %d.',i,b);
                end
            end
        else
            warning('rs:SmallOverlap','Skipping balancing for tile %d: insufficient overlap.',i);
        end
    end
    % False padding also treats the outer output-grid edge as a boundary.
    pad=false(nr+2,nc+2); pad(2:end-1,2:end-1)=valid;
    d=bwdist(~pad); w=min(double(d(2:end-1,2:end-1))/opts.FeatherWidth,1);
    w(~valid)=0;
    for b=1:nb
        v=tile(:,:,b); v(~valid)=0; sums(:,:,b)=sums(:,:,b)+v.*w;
    end
    weights=weights+w;
end
mosaic=nan(nr,nc,nb);
valid=weights>0;
assert(any(valid(:)),'rs:NoValidData','No valid mosaic pixels.');
for b=1:nb
    a=sums(:,:,b); a(valid)=a(valid)./weights(valid); a(~valid)=NaN; mosaic(:,:,b)=a;
end
rs.writeRaster(outputFile,mosaic,Rout,meta);
if opts.Visualize
    figure('Name','Mosaic'); if nb>=3, image(rs.rgb(mosaic,[1 2 3])); else, imagesc(mosaic(:,:,1)); colorbar; end
    axis image; title('Mosaic (display stretch)');
end
end
