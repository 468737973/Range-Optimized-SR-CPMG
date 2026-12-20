function TR = readTRFile(filename)
    fid = fopen(filename, 'r');
    if fid == -1
        error('无法打开文件: %s', filename);
    end

    TR = [];
    while ~feof(fid)
        line = fgetl(fid);
        if isempty(line)
            continue;
        end
        % 去除'm'后缀并转换为数值
        if line(end) == 'm' || line(end) == 'M'
            value = str2double(line(1:end-1));
        else
            value = str2double(line);
        end
        TR = [TR, value];
    end
    fclose(fid);
end