function gen_matlab_reference(calfem_dir, case_file, result_file)
% Call the MATLAB CALFEM functions with the cases in case_file and write the
% results to result_file. Started by gen_matlab_reference.py.

addpath(calfem_dir);
% Each case has a call, such as 'bar1e([1 4], [2 1.5])', and the number of results
cases = jsondecode(fileread(case_file));
fid = fopen(result_file, 'w');
fprintf(fid, '[');
for i = 1:numel(cases)
    c = cases(i);
    if i > 1
        fprintf(fid, ',\n');
    end
    result = cell(1, c.nout);
    try
        [~, result{:}] = evalc(c.call);
        fprintf(fid, '[');
        for j = 1:c.nout
            if j > 1
                fprintf(fid, ', ');
            end
            write_matrix(fid, full(result{j}));
        end
        fprintf(fid, ']');
    catch err
        fprintf(fid, '%s', jsonencode(['ERROR: ' err.message]));
    end
end
fprintf(fid, ']\n');
fclose(fid);
end

function write_matrix(fid, A)
% All digits, one list for each row
rows = cell(1, size(A, 1));
for i = 1:size(A, 1)
    rows{i} = ['[' strjoin(compose('%.17g', A(i, :)), ', ') ']'];
end
fprintf(fid, '[%s]', strjoin(rows, ', '));
end
