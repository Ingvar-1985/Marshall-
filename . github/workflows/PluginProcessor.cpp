#include "PluginProcessor.h"

#include <algorithm>
#include <cmath>
#include <memory>
#include <vector>

JCM2203Lite2xAudioProcessor::JCM2203Lite2xAudioProcessor()
    : AudioProcessor(BusesProperties()
                         .withInput("Input", juce::AudioChannelSet::stereo(), true)
                         .withOutput("Output", juce::AudioChannelSet::stereo(), true)),
      apvts(*this, nullptr, "PARAMETERS", createParameterLayout())
{
}

juce::AudioProcessorValueTreeState::ParameterLayout
JCM2203Lite2xAudioProcessor::createParameterLayout()
{
    std::vector<std::unique_ptr<juce::RangedAudioParameter>> params;

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("gain1", 1), "GAIN 1",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.896f));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("gain2", 1), "GAIN 2",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.760f));

    params.push_back(std::make_unique<juce::AudioParameterBool>(
        juce::ParameterID("high1", 1), "High 1 (2.2nF)", false));

    params.push_back(std::make_unique<juce::AudioParameterBool>(
        juce::ParameterID("high2", 1), "High 2 (2.2pF)", false));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("treble", 1), "TREBLE",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.460f));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("bass", 1), "BASS",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.608f));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("middle", 1), "MIDDLE",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.500f));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("master", 1), "MASTER",
        juce::NormalisableRange<float>(0.0f, 1.0f, 0.001f), 0.420f));

    params.push_back(std::make_unique<juce::AudioParameterFloat>(
        juce::ParameterID("inputVolts", 1), "Input Trim (V @ 0dBFS)",
        juce::NormalisableRange<float>(0.10f, 2.50f, 0.01f, 0.6f), 0.80f));

    params.push_back(std::make_unique<juce::AudioParameterChoice>(
        juce::ParameterID("osMode", 1), "Oversampling",
        juce::StringArray { "1x (Eco / Direct)", "2x (Minimal)", "4x (HQ)" }, 1));

    return { params.begin(), params.end() };
}

#ifndef JucePlugin_PreferredChannelConfigurations
bool JCM2203Lite2xAudioProcessor::isBusesLayoutSupported(const BusesLayout& layouts) const
{
    const auto mainOut = layouts.getMainOutputChannelSet();
    if (mainOut != juce::AudioChannelSet::mono() && mainOut != juce::AudioChannelSet::stereo())
        return false;
    return layouts.getMainInputChannelSet() == mainOut;
}
#endif

void JCM2203Lite2xAudioProcessor::prepareToPlay(double sampleRate, int samplesPerBlock)
{
    currentBaseSampleRate = sampleRate;
    preparedNumChannels = std::clamp(getTotalNumOutputChannels(), 1, static_cast<int>(channels.size()));
    const auto totalOutChannels = static_cast<size_t>(preparedNumChannels);

    oversampling2x = std::make_unique<juce::dsp::Oversampling<double>>(
        totalOutChannels,
        1,
        juce::dsp::Oversampling<double>::filterHalfBandPolyphaseIIR,
        true);
    oversampling2x->initProcessing(static_cast<size_t>(samplesPerBlock));

    oversampling4x = std::make_unique<juce::dsp::Oversampling<double>>(
        totalOutChannels,
        2,
        juce::dsp::Oversampling<double>::filterHalfBandPolyphaseIIR,
        true);
    oversampling4x->initProcessing(static_cast<size_t>(samplesPerBlock));

    doubleScratchBuffer.setSize(preparedNumChannels, samplesPerBlock, false, true, true);

    activeOsMode = static_cast<int>(std::lround(apvts.getRawParameterValue("osMode")->load()));
    const double factor = (activeOsMode == 0) ? 1.0 : (activeOsMode == 1 ? 2.0 : 4.0);
    setLatencySamples(activeOsMode == 0
                          ? 0
                          : static_cast<int>(std::lround((activeOsMode == 1 ? oversampling2x : oversampling4x)->getLatencyInSamples())));

    gain1Smoothed.reset(sampleRate, 0.015);
    gain2Smoothed.reset(sampleRate, 0.015);
    trebleSmoothed.reset(sampleRate, 0.015);
    bassSmoothed.reset(sampleRate, 0.015);
    middleSmoothed.reset(sampleRate, 0.015);
    masterSmoothed.reset(sampleRate, 0.015);
    inputVoltsSmoothed.reset(sampleRate, 0.015);

    updateDspParameters(true);

    for (auto& ch : channels)
        ch.prepare(sampleRate * factor);
}

void JCM2203Lite2xAudioProcessor::releaseResources()
{
    if (oversampling2x != nullptr) oversampling2x->reset();
    if (oversampling4x != nullptr) oversampling4x->reset();
}

void JCM2203Lite2xAudioProcessor::updateDspParameters(bool immediate)
{
    const auto g1 = static_cast<double>(apvts.getRawParameterValue("gain1")->load());
    const auto g2 = static_cast<double>(apvts.getRawParameterValue("gain2")->load());
    const auto tr = static_cast<double>(apvts.getRawParameterValue("treble")->load());
    const auto ba = static_cast<double>(apvts.getRawParameterValue("bass")->load());
    const auto mi = static_cast<double>(apvts.getRawParameterValue("middle")->load());
    const auto ma = static_cast<double>(apvts.getRawParameterValue("master")->load());
    const auto iv = static_cast<double>(apvts.getRawParameterValue("inputVolts")->load());

    if (immediate)
    {
        gain1Smoothed.setCurrentAndTargetValue(g1);
        gain2Smoothed.setCurrentAndTargetValue(g2);
        trebleSmoothed.setCurrentAndTargetValue(tr);
        bassSmoothed.setCurrentAndTargetValue(ba);
        middleSmoothed.setCurrentAndTargetValue(mi);
        masterSmoothed.setCurrentAndTargetValue(ma);
        inputVoltsSmoothed.setCurrentAndTargetValue(iv);
    }
    else
    {
        gain1Smoothed.setTargetValue(g1);
        gain2Smoothed.setTargetValue(g2);
        trebleSmoothed.setTargetValue(tr);
        bassSmoothed.setTargetValue(ba);
        middleSmoothed.setTargetValue(mi);
        masterSmoothed.setTargetValue(ma);
        inputVoltsSmoothed.setTargetValue(iv);
    }
}

void JCM2203Lite2xAudioProcessor::processBlock(juce::AudioBuffer<float>& buffer, juce::MidiBuffer&)
{
    processInternal(buffer);
}

void JCM2203Lite2xAudioProcessor::processBlock(juce::AudioBuffer<double>& buffer, juce::MidiBuffer&)
{
    processInternal(buffer);
}

template <typename SampleType>
void JCM2203Lite2xAudioProcessor::processInternal(juce::AudioBuffer<SampleType>& buffer)
{
    juce::ScopedNoDenormals noDenormals;

    const int numSamples = buffer.getNumSamples();
    const int numIn = getTotalNumInputChannels();
    const int numOut = getTotalNumOutputChannels();

    for (int ch = numIn; ch < numOut; ++ch)
        buffer.clear(ch, 0, numSamples);

    const int activeCh = std::min({ preparedNumChannels, numOut, buffer.getNumChannels() });
    if (numSamples <= 0 || activeCh <= 0)
        return;

    const int requestedOs = static_cast<int>(std::lround(apvts.getRawParameterValue("osMode")->load()));
    if (requestedOs != activeOsMode)
    {
        activeOsMode = requestedOs;
        const double factor = (activeOsMode == 0) ? 1.0 : (activeOsMode == 1 ? 2.0 : 4.0);
        if (oversampling2x != nullptr) oversampling2x->reset();
        if (oversampling4x != nullptr) oversampling4x->reset();
        setLatencySamples(activeOsMode == 0
                              ? 0
                              : static_cast<int>(std::lround((activeOsMode == 1 ? oversampling2x : oversampling4x)->getLatencyInSamples())));
        for (auto& ch : channels)
            ch.prepare(currentBaseSampleRate * factor);
    }

    updateDspParameters(false);

    gain1Smoothed.skip(numSamples);
    gain2Smoothed.skip(numSamples);
    trebleSmoothed.skip(numSamples);
    bassSmoothed.skip(numSamples);
    middleSmoothed.skip(numSamples);
    masterSmoothed.skip(numSamples);
    inputVoltsSmoothed.skip(numSamples);

    jcm2203::PreampParameters dspParams;
    dspParams.gain1  = gain1Smoothed.getCurrentValue();
    dspParams.gain2  = gain2Smoothed.getCurrentValue();
    dspParams.high1  = apvts.getRawParameterValue("high1")->load() > 0.5f;
    dspParams.high2  = apvts.getRawParameterValue("high2")->load() > 0.5f;
    dspParams.treble = trebleSmoothed.getCurrentValue();
    dspParams.bass   = bassSmoothed.getCurrentValue();
    dspParams.middle = middleSmoothed.getCurrentValue();
    dspParams.master = masterSmoothed.getCurrentValue();
    dspParams.inputGainVolts = inputVoltsSmoothed.getCurrentValue();

    doubleScratchBuffer.setSize(preparedNumChannels, numSamples, false, false, true);

    bool isDualMonoIdentical = (activeCh == 2 && numIn >= 2);
    if (isDualMonoIdentical)
    {
        const auto* srcL = buffer.getReadPointer(0);
        const auto* srcR = buffer.getReadPointer(1);
        for (int i = 0; i < numSamples; ++i)
        {
            if (std::abs(static_cast<double>(srcL[i]) - static_cast<double>(srcR[i])) > 1.0e-7)
            {
                isDualMonoIdentical = false;
                break;
            }
        }
    }

    const int channelsToSolve = isDualMonoIdentical ? 1 : activeCh;

    for (int ch = 0; ch < channelsToSolve; ++ch)
    {
        const auto* src = buffer.getReadPointer(ch);
        auto* dst = doubleScratchBuffer.getWritePointer(ch);
        for (int i = 0; i < numSamples; ++i)
            dst[i] = static_cast<double>(src[i]);
    }
    if (isDualMonoIdentical && activeCh == 2)
        doubleScratchBuffer.copyFrom(1, 0, doubleScratchBuffer, 0, 0, numSamples);

    if (activeOsMode == 0)
    {
        for (int ch = 0; ch < channelsToSolve; ++ch)
        {
            auto& solver = channels[static_cast<size_t>(ch)];
            solver.setParameters(dspParams);
            double* chPtr = doubleScratchBuffer.getWritePointer(ch);
            for (int i = 0; i < numSamples; ++i)
                chPtr[i] = solver.processSample(chPtr[i]);
        }
    }
    else
    {
        auto* os = (activeOsMode == 1) ? oversampling2x.get() : oversampling4x.get();
        if (os != nullptr)
        {
            juce::dsp::AudioBlock<double> fullBlock(doubleScratchBuffer);
            auto osBlock = os->processSamplesUp(fullBlock);
            const size_t osSamples = osBlock.getNumSamples();

            for (int ch = 0; ch < channelsToSolve; ++ch)
            {
                auto& solver = channels[static_cast<size_t>(ch)];
                solver.setParameters(dspParams);
                double* chPtr = osBlock.getChannelPointer(static_cast<size_t>(ch));
                for (size_t i = 0; i < osSamples; ++i)
                    chPtr[i] = solver.processSample(chPtr[i]);
            }

            if (isDualMonoIdentical && activeCh == 2)
                std::copy_n(osBlock.getChannelPointer(0), osSamples, osBlock.getChannelPointer(1));

            os->processSamplesDown(fullBlock);
        }
    }

    for (int ch = 0; ch < channelsToSolve; ++ch)
    {
        const auto* src = doubleScratchBuffer.getReadPointer(ch);
        auto* dst = buffer.getWritePointer(ch);
        for (int i = 0; i < numSamples; ++i)
            dst[i] = static_cast<SampleType>(src[i]);
    }

    if (isDualMonoIdentical && activeCh == 2)
        buffer.copyFrom(1, 0, buffer, 0, 0, numSamples);
}

juce::AudioProcessorEditor* JCM2203Lite2xAudioProcessor::createEditor()
{
    return new juce::GenericAudioProcessorEditor(*this);
}

void JCM2203Lite2xAudioProcessor::getStateInformation(juce::MemoryBlock& destData)
{
    if (auto state = apvts.copyState().createXml())
        copyXmlToBinary(*state, destData);
}

void JCM2203Lite2xAudioProcessor::setStateInformation(const void* data, int sizeInBytes)
{
    if (auto xml = getXmlFromBinary(data, sizeInBytes))
        if (xml->hasTagName(apvts.state.getType()))
            apvts.replaceState(juce::ValueTree::fromXml(*xml));
}

juce::AudioProcessor* JUCE_CALLTYPE createPluginFilter()
{
    return new JCM2203Lite2xAudioProcessor();
}
