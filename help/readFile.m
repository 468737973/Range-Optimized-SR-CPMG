function data = readFile(filename)
    fid = fopen(filename, 'r');
    if fid == -1
        error('无法打开文件: %s', filename);
    end

    data = [];
    while ~feof(fid)
        line = fgetl(fid);
        if isempty(line)
            continue;
        end
 
        value = str2double(line);
        
        data = [data, value];
    end
    fclose(fid);
end