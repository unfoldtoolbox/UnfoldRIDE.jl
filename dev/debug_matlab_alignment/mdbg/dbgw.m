function dbgw(file,name,x)
x=double(x); h5create(file,name,size(x)); h5write(file,name,x);
