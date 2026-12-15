function hash = hashFile(file)
%HASHFILE SHA-256 of file bytes, streamed without loading the complete file.
fid=fopen(file,'rb');
if fid<0,error('PHASE:HashFile','Cannot read %s.',file);end
cleanup=onCleanup(@()fclose(fid)); %#ok<NASGU>
digest=java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes=fread(fid,1048576,'*uint8');
    if isempty(bytes),break;end
    digest.update(typecast(bytes,'int8'));
end
hash=lower(reshape(dec2hex(typecast(digest.digest(),'uint8'),2)',1,[]));
end
