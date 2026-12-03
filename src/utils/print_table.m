function print_table(filename,headers,firstcol,cols,fmts)
%PRINT_TABLE Print a table on screen and in a LaTeX-style text file.
%   print_table(filename,headers,firstcol,cols,fmts)
%     filename - output file ('' for screen only)
%     headers  - cell array of column titles (including the first column)
%     firstcol - column vector of integers (values of n)
%     cols     - cell array of column vectors (same length as firstcol);
%                NaN entries are left empty
%     fmts     - cell array of printf formats, one for each entry of cols
    fids = 1;
    if ~isempty(filename)
        fids(2) = fopen(filename,'w');
    end
    for f = fids
        fprintf(f,'%s\n',strjoin(headers,' & '));
        for r = 1:numel(firstcol)
            row = sprintf('%d',firstcol(r));
            for c = 1:numel(cols)
                v = cols{c}(r);
                if isnan(v), s = ''; else, s = sprintf(fmts{c},v); end
                row = [row ' & ' s]; %#ok<AGROW>
            end
            fprintf(f,'%s \\\\\n',row);
        end
    end
    if numel(fids)>1, fclose(fids(2)); end
end
