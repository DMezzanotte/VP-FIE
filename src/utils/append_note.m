function append_note(filename,text)
%APPEND_NOTE Append a comment line (starting with %) to a text file and echo it on screen.
    fprintf('%% %s\n',text);
    fid = fopen(filename,'a'); fprintf(fid,'%% %s\n',text); fclose(fid);
end
