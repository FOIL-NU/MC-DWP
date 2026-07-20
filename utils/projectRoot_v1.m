function rootFolder = projectRoot_v1()
%PROJECTROOT_V1 Return the root folder of the cloned MC-DWP repository.

utilsFolder = fileparts(mfilename('fullpath'));
rootFolder = fileparts(utilsFolder);

end

