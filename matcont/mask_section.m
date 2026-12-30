function a=mask_section
a=mask_mc;
a{10}=@section;
end
function val=section(~,~,R,~)
val=R-.75;
end
