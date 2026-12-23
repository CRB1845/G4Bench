import pandas as pd
import tensorflow as tf
pd.options.mode.chained_assignment = None  # default='warn'
from mm_utils import *
from models import gen_model, pearson
from mm_gen import MissGen
from tensorflow.keras.models import load_model
import pickle
import argparse
from scipy.stats import pearsonr
import os
from tensorflow.keras.callbacks import ModelCheckpoint


def user_input():
    parser = argparse.ArgumentParser()
    parser.add_argument('-tp2', '--test_path', help='Path to test data (e.g., chr1)', type=str, required=False)
    parser.add_argument('-f', '--flank_size', help='Number of nt\'s to pad the sequence on each side',
                        type=int, default=0, required=False)
    parser.add_argument('-tp', '--train_path', help='Path to data', type=str, required=True)
    parser.add_argument('-gp', '--genome_path', help='Path to genome fasta file', type=str, required=True)
    parser.add_argument('-vp', '--val_path', help='Path to validation data', type=str, required=False)
    parser.add_argument('-op', '--out_path', help='Path for general diractory for saving outputs', type=str,
                        required=True)
    parser.add_argument('-ne', '--num_epochs', help='Number of training epochs', type=int, required=False, default=1)
    parser.add_argument('-bs', '--batch_size', help='Number of samples in a mini-batch', type=int, required=False,
                        default=256)
    parser.add_argument('-fs', '--filter_size', nargs='+',
                    help='Size of 1D-conv filter, one integer argument for base model and two for split',
                    type=int, default=[95])
    parser.add_argument('-mp', '--model_path', help='Path to pre-trained model. '
                                                    'If provided with \'train\' parameter, '
                                                    'the model will be fine-tuned, otherwise the model '
                                                    'is used for prediction', type=str, required=False)
    parser.add_argument('-vn', '--val_n', help='Encoding of base N.', type=float, required=False, default=0.25)
    parser.add_argument('-af', '--add_flank', help='Pass if a flank is to be added only of one side of the main bin.',
                        type=str, required=False, choices=['first', 'last'])
    parser.add_argument('-w', '--workers', help='Number of workers for batch generation.', type=int,
                        required=False, default=13)
    parser.add_argument('-q', '--max_queue_size', help='Max queu size.', type=int,
                        required=False, default=30)

    args = parser.parse_args()
    arguments = vars(args)

    return arguments


def main(args):
    # Configure the GPU
    gpus = tf.config.experimental.list_physical_devices('GPU')
    if gpus:
        try:
            for gpu in gpus:
                tf.config.experimental.set_memory_growth(gpu, True)
        except RuntimeError as e:
            print(e)

    # Parameters
    p = args['out_path']
    flank = args['flank_size']
    w = 215
    filters = 256
    lr = 1e-3
    hidden = 32
    filter_size = args['filter_size']
    input_shape = (w + (flank * 2), 4)

    # Create the output directory
    os.makedirs(p, exist_ok=True)

    # Model
    if args['model_path']:
        model = load_model(args['model_path'], custom_objects={"pearson": pearson})
    else:
        model = gen_model(input_shape, num_filters=filters, filter_size=filter_size, lr=lr, fc=hidden)

    print(model.summary())

    # Training set
    train_locs = pd.read_csv(args['train_path'], header=None, names=["chr", "start", "end", "mm", "mp"], sep='\t')
    train_locs = train_locs[train_locs['end'] - train_locs['start'] == w].reset_index(drop=True)
    print(f"[INFO] Number of training samples: {len(train_locs)}")
    chr_list = list(train_locs['chr'].unique())
    genome = read_genome(args['genome_path'], chr_list)
    train_gen = MissGen(bs=args['batch_size'], genome=genome, locs=train_locs, stat='train', flank=flank, val_N=args['val_n'])

    # Validation set
    val_gen = None
    val_steps = None
    if args['val_path']:
        val_locs = pd.read_csv(args['val_path'], header=None, names=["chr", "start", "end", "mm", "mp"], sep='\t')
        val_locs = val_locs[val_locs['end'] - val_locs['start'] == w].reset_index(drop=True)
        val_chr_list = list(val_locs['chr'].unique())
        val_genome = read_genome(args['genome_path'], val_chr_list)
        val_gen = MissGen(bs=args['batch_size'], genome=val_genome, locs=val_locs, stat='train', flank=flank, val_N=args['val_n'])
        val_steps = int(len(val_gen))

    # Callbacks
    cb = [ModelCheckpoint(os.path.join(p, 'model{epoch:02d}.h5'), save_freq='epoch', verbose=1)]

    # Train the model
    history = model.fit(x=train_gen, validation_data=val_gen,
                    steps_per_epoch=int(len(train_gen)),
                    validation_steps=val_steps,
                    shuffle=False,
                    epochs=args['num_epochs'],
                    callbacks=cb,
                    verbose=2)


    # Save the training history
    with open(os.path.join(p, "history.pkl"), "wb") as out:
        pickle.dump(history.history, out)
    model.save(os.path.join(p, 'model.h5'))

    # Evaluate on the validation set
    if val_gen is not None:
        pred = model.predict(val_gen, verbose=2).squeeze()
        val_locs['score'] = pred
        val_locs.to_csv(os.path.join(p, 'results.csv'), index=False)
        r = pearsonr(pred, val_locs['mm'])
        print(f'Validation set: Pearson correlation = {r[0]:.3f}, p-value = {r[1]:.3f}')

    # Evaluate on the test set
    if args['test_path']:
        print("\n[INFO] Predicting on test set (chr1)...")
        test_locs = pd.read_csv(args['test_path'], header=None, names=["chr", "start", "end", "mm", "mp"], sep='\t')
        test_locs = test_locs[test_locs['end'] - test_locs['start'] == w].reset_index(drop=True)
        test_chr_list = list(test_locs['chr'].unique())
        test_genome = read_genome(args['genome_path'], test_chr_list)
        test_gen = MissGen(bs=args['batch_size'], genome=test_genome, locs=test_locs, stat='train', flank=flank, val_N=args['val_n'])
        test_pred = model.predict(test_gen, verbose=2).squeeze()
        test_locs['score'] = test_pred
        test_locs.to_csv(os.path.join(p, 'test_results_chr1.csv'), index=False)
        r_test = pearsonr(test_pred, test_locs['mm'])
        print(f'Test set (chr1): Pearson correlation = {r_test[0]:.3f}, p-value = {r_test[1]:.3f}')

if __name__ == "__main__":
    args = user_input()
    main(args)
