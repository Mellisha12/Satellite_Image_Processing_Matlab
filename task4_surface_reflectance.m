function [sr,toa,spectra] = task4_surface_reflectance(dnFile,mtlFile,outputFile,opts)
%TASK4_SURFACE_REFLECTANCE Landsat 8/9 L1 TOA + simplified DOS estimate.
% Input is a single-scene stack of B2,B3,B4,B5,B6,B7, in that order.
% Use scene-specific metadata; output is NOT official USGS Level-2 SR.
arguments
    dnFile (1,1) string
    mtlFile (1,1) string
    outputFile (1,1) string
    opts.QAMask logical = [] % true = keep; aligned cloud/shadow/saturation mask
    opts.SampleCoordinates struct = struct() % named [row,col] sample points
    opts.Interactive (1,1) logical = false
    opts.Visualize (1,1) logical = false
    opts.ClipReflectance (1,1) logical = false
    opts.TOAFile (1,1) string = ""
end
assert(dnFile~=outputFile && dnFile~=opts.TOAFile && ...
    (strlength(opts.TOAFile)==0||opts.TOAFile~=outputFile),'rs:Output','Use distinct input/output paths.');
assert(isfile(mtlFile),'rs:Metadata','Matching Level-1 MTL.txt is required.');
text=fileread(mtlFile);
spacecraft=regexp(text,'(?m)^\s*SPACECRAFT_ID\s*=\s*"?LANDSAT_([89])"?\s*$','tokens','once');
level=regexp(text,'(?m)^\s*PROCESSING_LEVEL\s*=\s*"?L1(?:TP|GT|GS)"?\s*$','once');
assert(~isempty(spacecraft)&&~isempty(level),'rs:Metadata','Expected Landsat 8/9 Collection 2 Level-1 metadata.');
sun=number(text,'SUN_ELEVATION');
assert(sun>0&&sun<=90,'rs:SunElevation','Invalid solar elevation.');
[A,R,meta]=rs.readRaster(dnFile,0);
[nr,nc,nb]=size(A);
assert(nb==6,'rs:Bands','Expected six bands B2–B7, in that order.');
valid=all(isfinite(A)&A>0&A<=65535,3);
if ~isempty(opts.QAMask)
    assert(isequal(size(opts.QAMask),[nr,nc]),'rs:QA','QA mask must match the DN grid.');
    valid=valid & opts.QAMask;
else
    warning('rs:NoQA','No QA mask: clouds, shadows and saturated pixels may contaminate estimates.');
end
assert(any(valid(:)),'rs:NoValidData','No valid DN pixels.');
toa=nan(size(A)); sr=toa;
for b=1:6
    band=b+1; mult=number(text,sprintf('REFLECTANCE_MULT_BAND_%d',band));
    add=number(text,sprintf('REFLECTANCE_ADD_BAND_%d',band));
    assert(mult>0,'rs:Metadata','Reflectance multiplier must be positive.');
    v=(mult*A(:,:,b)+add)/sind(sun); v(~valid)=NaN;
    toa(:,:,b)=v;
    % Simplified DOS: subtract estimated path reflectance, preserving 1%% dark target.
    offset=max(0,rs.percentile(v(valid),0.1)-0.01);
    s=v-offset;
    if opts.ClipReflectance, s=min(max(s,0),1); end
    sr(:,:,b)=s;
    fprintf('B%d: DOS offset %.6f; valid cells %d\n',band,offset,nnz(valid));
end
rs.writeRaster(outputFile,sr,R,meta); rs.writeRaster(opts.TOAFile,toa,R,meta);
wavelengths=[.482,.561,.655,.865,1.609,2.201];
coords=opts.SampleCoordinates;
if opts.Interactive
    names={'Vegetation','Water','Urban','BareSoil'};
    figure('Name','Choose sample locations'); image(rs.rgb(sr,[3 2 1])); axis image;
    for j=1:numel(names)
        title(['Select ',names{j}]); [x,y]=ginput(1);
        assert(~isempty(x),'rs:Sample','Selection cancelled.'); coords.(names{j})=[round(y),round(x)];
    end
end
names=fieldnames(coords); values=nan(numel(names),6);
for j=1:numel(names)
    rc=coords.(names{j}); validateattributes(rc,{'numeric'},{'vector','numel',2,'integer','positive'});
    assert(rc(1)<=nr&&rc(2)<=nc,'rs:Sample','Sample outside image: %s',names{j});
    p=sr(max(1,rc(1)-1):min(nr,rc(1)+1),max(1,rc(2)-1):min(nc,rc(2)+1),:);
    values(j,:)=reshape(mean(p,[1 2],'omitnan'),1,6)*100;
    if all(isnan(values(j,:))), warning('rs:Sample','No valid sample pixels for %s.',names{j}); end
end
spectra=struct('ClassNames',{names},'WavelengthMicrometers',wavelengths,'ReflectancePercent',values);
if opts.Visualize && ~isempty(names)
    figure('Name','Spectral signatures'); plot(wavelengths,values','-o','LineWidth',1.5);
    grid on; xlabel('Wavelength (micrometers)'); ylabel('Estimated reflectance (%)'); legend(names,'Interpreter','none');
end
end
function v=number(text,key)
pattern=['(?m)^\s*',key,'\s*=\s*([-+]?\d*\.?\d+(?:[eE][-+]?\d+)?)\s*$'];
t=regexp(text,pattern,'tokens','once');
assert(~isempty(t),'rs:Metadata','Missing required MTL field: %s',key);
v=str2double(t{1}); assert(isfinite(v),'rs:Metadata','Invalid MTL field: %s',key);
end
