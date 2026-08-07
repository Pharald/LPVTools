function openLpvExample(filename)
% Opens the example file given by filename

% code or livescript
if contains(filename,'.')
    if filename(end) == 'm'
        codefile = filename;
        livescriptfile = append(filename,'lx');
    end
else
    codefile = append(filename,'.m');
    livescriptfile = append(filename,'.mlx');
end

% open the file 
try
open(livescriptfile) % if a livescript version exists open it

catch

    try
    open(codefile) % if a livescript version doesn't exist, it will open the .m file
   
    catch
    error('Cannot find example file, check that LPVTools 2.0 and all sub-folders are on the path. Including the Documentation folder.')
    % can update to locate where LPVTools is installed and which example it is
    % in order to generate the full filepath
    end


end