function out = gaussian2dellipse(x,y,a,bx,by,cx,cy,d) 
% WZ 260513 v1 
% ref. 2023_Yeo_PhysicallyInformed\MC-DWP-main\gaussian2dcirc.m

out = a.*exp(-0.5*((x-bx)/cx).^2-0.5*((y-by)/cy).^2)+d;

end