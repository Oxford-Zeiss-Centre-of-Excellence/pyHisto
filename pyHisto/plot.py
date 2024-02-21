import matplotlib.pyplot as plt
from matplotlib_scalebar.scalebar import ScaleBar
import inspect

def plot_with_scale(image, *plt_args, scaling=1, pixel_size=1, **kwargs):
    plt_kwargs = list(inspect.signature(plt.subplots).parameters)
    plt_kwargs_dict = {k: kwargs.pop(k) for k in dict(kwargs) if k in plt_kwargs}

    scalebar_kwargs = list(inspect.signature(ScaleBar).parameters)
    scalebar_kwargs_dict = {k: kwargs.pop(k) for k in dict(kwargs) if k in scalebar_kwargs}

    fig, ax = plt.subplots(1,1, *plt_args, **plt_kwargs_dict)
    ax.imshow(image[::scaling,::scaling])
    ax.set_axis_off()
    scale_bar = ScaleBar(pixel_size*scaling, "um", **scalebar_kwargs_dict)
    ax.add_artist(scale_bar)

    return fig, ax

def plot_rgb_hist(image,*args,exclude_0=True,**kwargs):
    fig, ax = plt.subplots(1, 1, figsize=(3,3))
    image_channel_vector = image[:,:,0].ravel()
    if exclude_0:
        plt.hist(image_channel_vector[image_channel_vector!=0], bins=256, color='r',histtype='stepfilled',alpha=0.5)
    else:
        plt.hist(image_channel_vector, bins=256, color='r',histtype='stepfilled',alpha=0.5)

    image_channel_vector = image[:,:,1].ravel()
    if exclude_0:
        plt.hist(image_channel_vector[image_channel_vector!=0], bins=256, color='g',histtype='stepfilled',alpha=0.5)
    else:
        plt.hist(image_channel_vector, bins=256, color='r',histtype='stepfilled',alpha=0.5)
    
    image_channel_vector = image[:,:,2].ravel()
    if exclude_0:
        plt.hist(image_channel_vector[image_channel_vector!=0], bins=256, color='b',histtype='stepfilled',alpha=0.5)
    else:
        plt.hist(image_channel_vector, bins=256, color='r',histtype='stepfilled',alpha=0.5)

    plt.xlabel('Intensity')
    plt.ylabel('Frequency')
    plt.xlim((0,255))
    return fig, ax