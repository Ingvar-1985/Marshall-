#pragma once

#include <juce_audio_processors/juce_audio_processors.h>
#include <juce_dsp/juce_dsp.h>
#include "JCM2203Preamp.h"

#include <array>
#include <memory>

class JCM2203Lite2xAudioProcessor : public juce::AudioProcessor
{
public:
    JCM2203Lite2xAudioProcessor();
    ~JCM2203Lite2xAudioProcessor() override = default;

    void prepareToPlay(double sampleRate, int samplesPerBlock) override;
    void releaseResources() override;

#ifndef JucePlugin_PreferredChannelConfigurations
    bool isBusesLayoutSupported(const BusesLayout& layouts) const override;
#endif

    void processBlock(juce::AudioBuffer<float>&, juce::MidiBuffer&) override;
    void processBlock(juce::AudioBuffer<double>&, juce::MidiBuffer&) override;

    juce::AudioProcessorEditor* createEditor() override;
    bool hasEditor() const override { return true; }

    const juce::String getName() const override { return "JCM2203 Lite 2x"; }
    bool acceptsMidi() const override { return false; }
    bool producesMidi() const override { return false; }
    bool isMidiEffect() const override { return false; }
    double getTailLengthSeconds() const override { return 0.1; }

    int getNumPrograms() override { return 1; }
    int getCurrentProgram() override { return 0; }
    void setCurrentProgram(int) override {}
    const juce::String getProgramName(int) override { return "Default"; }
    void changeProgramName(int, const juce::String&) override {}

    void getStateInformation(juce::MemoryBlock& destData) override;
    void setStateInformation(const void* data, int sizeInBytes) override;

    juce::AudioProcessorValueTreeState apvts;

private:
    static juce::AudioProcessorValueTreeState::ParameterLayout createParameterLayout();

    template <typename SampleType>
    void processInternal(juce::AudioBuffer<SampleType>& buffer);

    void updateDspParameters(bool immediate = false);

    // Lightweight Polyphase IIR Oversamplers: 2x (Minimal default) and 4x (HQ)
    std::unique_ptr<juce::dsp::Oversampling<double>> oversampling2x;
    std::unique_ptr<juce::dsp::Oversampling<double>> oversampling4x;
    int activeOsMode = 1; // 0 = 1x (Eco / Direct), 1 = 2x (Minimal), 2 = 4x (HQ)
    int preparedNumChannels = 2;
    double currentBaseSampleRate = 44100.0;

    std::array<jcm2203::JCM2203PreampChannel, 2> channels;
    juce::AudioBuffer<double> doubleScratchBuffer;

    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> gain1Smoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> gain2Smoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> trebleSmoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> bassSmoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> middleSmoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> masterSmoothed;
    juce::SmoothedValue<double, juce::ValueSmoothingTypes::Linear> inputVoltsSmoothed;

    JUCE_DECLARE_NON_COPYABLE_WITH_LEAK_DETECTOR(JCM2203Lite2xAudioProcessor)
};
