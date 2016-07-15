function ima_fil = sarguinlsar(filename)
%SARGUINLSAR        An experimental GUI interface for NL-SAR
%%
%% sarguinlsar.m: An experimental GUI interface for NL-SAR
%%
%% This file is part of NL-SAR Toolbox version 0.7.
%%
%% Copyright Charles-Alban Deledalle (2015)
%% Email charles-alban.deledalle@math.u-bordeaux1.fr
%%
%% This software is a computer program whose purpose is to provide a
%% suite of tools to manipulate SAR images.
%%
%% This software is governed by the CeCILL license under French law and
%% abiding by the rules of distribution of free software. You can use,
%% modify and/ or redistribute the software under the terms of the CeCILL
%% license as circulated by CEA, CNRS and INRIA at the following URL
%% "http://www.cecill.info".
%%
%% As a counterpart to the access to the source code and rights to copy,
%% modify and redistribute granted by the license, users are provided only
%% with a limited warranty and the software's author, the holder of the
%% economic rights, and the successive licensors have only limited
%% liability.
%%
%% In this respect, the user's attention is drawn to the risks associated
%% with loading, using, modifying and/or developing or reproducing the
%% software by the user in light of its specific status of free software,
%% that may mean that it is complicated to manipulate, and that also
%% therefore means that it is reserved for developers and experienced
%% professionals having in-depth computer knowledge. Users are therefore
%% encouraged to load and test the software's suitability as regards their
%% requirements in conditions enabling the security of their systems and/or
%% data to be ensured and, more generally, to use and operate it in the
%% same conditions as regards security.
%%
%% The fact that you are presently reading this means that you have had
%% knowledge of the CeCILL license and that you accept its terms.
%%
%%
%% Started on  Wed Jul 24 16:00:24 2013 Charles-Alban Deledalle
%% Last update Wed Jul 24 16:01:00 2013 Charles-Alban Deledalle

    if nargin < 1
        [fn, pn] = uigetfile('*.rat', 'Open as');
        filename = [ pn '/' fn ];
    end
    if ~exist(filename)
        error(sprintf('%s: no such file or directory'));
    end

    stats = 0;
    noise = [];
    ima_nse = [];
    ima_fil = [];
    ima_look = [];
    ima_hW = [];
    ima_hP = [];
    ima_S = [];
    ima_weights = [];
    ima_weights_signal = [];
    var = 'enl';
    weight = 'weight';
    hWmax = 0;

    h = openfig('sarguinlsar.fig', 'new', 'invisible');
    set(h,'HitTest','off')
    set(gcf, 'units','normalized','outerposition',[0 0 1 1]);
    g = guihandles(h);

    set(gcf, 'CurrentAxes', g.axes3); axis off; axis image
    set(gcf, 'CurrentAxes', g.axes4); axis off; axis image
    set(gcf, 'CurrentAxes', g.axes5); axis off; axis image
    set(gcf,'toolbar','figure');
    linkaxes([g.axes1 g.axes3 g.axes4])

    openimage(filename)

    set(g.pushbutton1, 'Callback', @(gco, event, dumy) updatenoise());
    set(g.pushbutton2, 'Callback', @(gco, event, dumy) runnlsar('default'));
    set(g.pushbutton3, 'Callback', @(gco, event, dumy) save());
    set(g.pushbutton4, 'Callback', @(gco, event, dumy) opennoise());
    set(g.pushbutton5, 'Callback', @(gco, event, dumy) openimage());
    set(g.pushbutton8, 'Callback', @(gco, event, dumy) runnlsar('preview'));
    set(g.slider1, 'Callback',     @(gco, event, dumy) slidevar());
    set(g.slider2, 'Callback',     @(gco, event, dumy) slide2var());
    set(g.slider3, 'Callback',     @(gco, event, dumy) slide3var());
    set(g.slider4, 'Callback',     @(gco, event, dumy) slide2var());
    set(g.slider5, 'Callback',     @(gco, event, dumy) slide3var());
    set(h, 'Visible', 'on');
    waitfor(h);
    if stats ~= 0
        sarnlstats_free(stats);
    end

    function updatenoise()
        noise = sarguihomogeneous(ima_nse);

        set(gcf, 'CurrentAxes', g.axes2);
        sarshow(noise);
        xlim([0 size(noise, 3)]+0.5);
        ylim([0 size(noise, 4)]+0.5);
    end

    function runnlsar(mode)
        switch mode
          case 'preview'
            hWmin = get(g.popupmenu7, 'Value');
            hPmin = get(g.popupmenu8, 'Value');
            hWmax = get(g.popupmenu3, 'Value');
            hPmax = get(g.popupmenu4, 'Value');
          otherwise
            hWmin = get(g.popupmenu5, 'Value');
            hPmin = get(g.popupmenu6, 'Value');
            hWmax = get(g.popupmenu1, 'Value');
            hPmax = get(g.popupmenu2, 'Value');
        end
        h_nlsartoolbox = 0; % For the waitbar to appear
        if stats ~= 0
            sarnlstats_free(stats);
        end
        stats = sarnlstats(noise, 1, 1, hWmin, hWmax, hPmin, hPmax);
        [ima_fil, ima_look, ima_hW, ima_hP, ima_S] = ...
            sarnlsar(ima_nse, stats, 1);

        figure(h)
        set(gcf, 'CurrentAxes', g.axes3);
        sarshow(ima_fil);
        xlim([0 size(ima_fil, 3)]+0.5);
        ylim([0 size(ima_fil, 4)]+0.5);

        set(get(g.axes3,'Children'), 'ButtonDownFcn', ...
                          @(gco, event) getweights());

        set(g.slider3, 'Value', 3/12);
        set(g.slider5, 'Value', 0.7/2);

        var = 'enl';
        set(g.slider1, 'Value', sqrt(2/(2*hWmax+1)));
        slidevar();
    end

    function changevar()
        switch var
          case 'enl'
            var = 'hW';
            set(g.slider1, 'Value', 0.99);
          case 'hW'
            var = 'hP';
            set(g.slider1, 'Value', 0.99);
          case 'hP'
            var = 'S';
            set(g.slider1, 'Value', 0.99);
          case 'S'
            var = 'enl';
            set(g.slider1, 'Value', sqrt(2/(2*hWmax+1)));
        end
        slidevar()
    end

    function slidevar()
        set(gcf, 'CurrentAxes', g.axes4);
        switch var
          case 'enl'
            set(g.text10, 'String', 'Local ENL');
            imagesc(sqrt(ima_look'));
            caxis([0 get(g.slider1, 'Value')*max(sqrt(ima_look(:)))]);
          case 'hW'
            set(g.text10, 'String', 'Local seach window size');
            imagesc(ima_hW');
            caxis([0 get(g.slider1, 'Value')*max(ima_hW(:))]);
          case 'hP'
            set(g.text10, 'String', 'Local patch size');
            imagesc(ima_hP');
            caxis([0 get(g.slider1, 'Value')*max(ima_hP(:))]);
          case 'S'
            set(g.text10, 'String', 'Local scale');
            imagesc(ima_S');
            caxis([0 get(g.slider1, 'Value')*max(ima_S(:))]);
        end
        colormap(gray);
        axis image;
        axis off;

        set(get(gca,'Children'), 'ButtonDownFcn', @(x, y) changevar());
    end

    function openimage(filename)
        if nargin < 1
            [fn, pn] = uigetfile('*.rat', 'Open as');
            filename = [ pn '/' fn ];
        end
        if ~exist(filename)
            error(sprintf('%s: no such file or directory'));
        end

        [M, N, D] = sarinfo(filename);
        xoffset = double(floor((M - min(M, 512)) / 2));
        yoffset = double(floor((N - min(N, 512)) / 2));
        M = double(min(M, 512));
        N = double(min(N, 512));
        ima_nse = sarread(filename, double(xoffset), double(yoffset), double(M), double(N));

        W = 48;
        hom = sarhomogeneous(ima_nse, W);
        [~, idx] = sort(hom(:), 'descend');
        [i, j] = ind2sub([N, M], idx(1));
        noise = ima_nse(:, :, ...
                        mod(i-1 + (1:W) - 1, N) + 1, ...
                        mod(j-1 + (1:W) - 1, M) + 1);

        set(gcf, 'CurrentAxes', g.axes1);
        sarshow(ima_nse);
        xlim([0 size(ima_nse, 3)]+0.5);
        ylim([0 size(ima_nse, 4)]+0.5);

        set(gcf, 'CurrentAxes', g.axes2);
        sarshow(noise);
        xlim([0 size(noise, 3)]+0.5);
        ylim([0 size(noise, 4)]+0.5);

        delete(allchild(g.axes3))
        delete(allchild(g.axes4))
        delete(allchild(g.axes5))

        set(g.slider2, 'Value', 3/12);
        set(g.slider4, 'Value', 0.7/2);

        set(gcf, 'CurrentAxes', g.axes3); axis off; axis image
        set(gcf, 'CurrentAxes', g.axes4); axis off; axis image
        set(gcf, 'CurrentAxes', g.axes5); axis off; axis image

    end

    function opennoise(filename)
        if nargin < 1
            [fn, pn] = uigetfile('*.rat', 'Open as');
            filename = [ pn '/' fn ];
        end
        if ~exist(filename)
            error(sprintf('%s: no such file or directory'));
        end

        noise = sarread(filename);

        set(gcf, 'CurrentAxes', g.axes2);
        sarshow(noise);
        xlim([0 size(noise, 3)]+0.5);
        ylim([0 size(noise, 4)]+0.5);
    end

    function getweights()
        point1 = get(g.axes3, 'CurrentPoint');
        x = round(point1(1, 1));
        y = round(point1(1, 2));
        a = double(ima_hW(x, y));
        b = double(ima_hP(x, y));
        c = double(ima_S(x, y));
        ima_weights = sargetweights(ima_nse, stats, y-1, x-1, ...
                                    a, b, c);
        [~, ~, N, M] = size(ima_nse);
        ima_weights_signal = ima_nse(:,:, ...
                                     mod(x+(-a:a) - 1, N) + 1, ...
                                     mod(y+(-a:a) - 1, M) + 1);
        %ima_weights(a+1, a+1) = 0;
        weight = 'weight';
        switchweights();
        set(get(g.axes5,'Children'), 'ButtonDownFcn', ...
                          @(gco, event) switchweights());

    end

    function switchweights()
        set(gcf, 'CurrentAxes', g.axes5);
        switch weight
          case 'weight'
            imagesc(ima_weights');
            %caxis([0 1]);
            colormap(gray);
            axis image;
            axis off;
            weight = 'signal';
          case 'signal'
            sarshow(ima_weights_signal);
            xlim([0 size(ima_weights_signal, 3)]+0.5);
            ylim([0 size(ima_weights_signal, 4)]+0.5);
            weight = 'weight';
        end
        set(get(g.axes5,'Children'), 'ButtonDownFcn', ...
                          @(gco, event) switchweights());
    end

    function slide2var()
        set(gcf, 'CurrentAxes', g.axes1);
        sarshow(ima_nse, get(g.slider2, 'Value')*12, get(g.slider4, 'Value')*2);
        xlim([0 size(ima_nse, 3)]+0.5);
        ylim([0 size(ima_nse, 4)]+0.5);
    end

    function slide3var()
        set(gcf, 'CurrentAxes', g.axes3);
        sarshow(ima_fil, get(g.slider3, 'Value')*12, get(g.slider5, 'Value')*2);
        xlim([0 size(ima_fil, 3)]+0.5);
        ylim([0 size(ima_fil, 4)]+0.5);

        set(get(g.axes3,'Children'), 'ButtonDownFcn', ...
                          @(gco, event) getweights());
    end

    function save()
        if isempty(ima_fil)
            return
        end
        [fn, pn] = uiputfile('*.rat', 'Save as', 'result.rat');
        sarwrite(ima_fil, [pn '/' fn]);
        sarwrite(noise, [pn '/' fn(1:end-4) '.noise.rat']);
        sarnlstats_write(stats, [pn '/' fn(1:end-4) '.noise.stats']);
    end
end
